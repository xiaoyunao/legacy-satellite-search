"""Bind saved memberships and preserve the verified private release in durable NERSC storage."""

import argparse
import os
import hashlib
import tarfile
from pathlib import Path
import shutil
import subprocess

from scripts.v16_entry import OUT
from scripts.v16_modes import existing, ROOT
from scripts.v15_candidate import read, OUT as V1
from ls_satsearch.run import read_csv, write_csv, write_json, sha


def bind_inputs():
    dest = OUT / "input_members"
    dest.mkdir(exist_ok=True)
    rows = read(OUT / "branch_bindings.json")
    available = {r["number"]: r for r in rows}
    receipts = []
    ledger = read_csv(OUT / "mode_ledger.csv")
    historical = {
        r["branch"]: r
        for r in ledger
        if "missing_members" in r.get("failures", "").split("|") and r.get("branch")
    }
    if set(historical) - set(available):
        import hashlib

        for mc in read_csv(ROOT / "catalogue/candidate_modes.csv"):
            if mc["source_kind"] != "C_followup" or mc["fit_status"] != "complete":
                continue
            key = "B" + hashlib.sha256(mc["record_id"].encode()).hexdigest()[:12]
            if key in historical and key not in available:
                row = existing(historical[key], mc)
                assert row and row["member_hash"] == historical[key]["member_hash"]
                available[key] = row
    for name, row in available.items():
        source = Path(row["member"])
        digest = row["member_hash"]
        path = dest / (digest + ".npz")
        if not path.exists():
            assert sha(source) == digest
            shutil.copyfile(source, path)
        receipts.append(
            dict(
                branch=name,
                sha256=digest,
                archived=str(path.relative_to(OUT)),
                original_path=str(source),
                legacy_binding=name in historical,
            )
        )
    assert set(historical) <= set(available)
    write_csv(OUT / "membership_sources.csv", receipts)


def archive():
    if not (OUT / "membership_sources.csv").exists():
        bind_inputs()
    base = Path.home() / "projects/legacy-satellite-search/private"
    home_release = base / OUT.name
    home_release.mkdir(mode=0o700, parents=True, exist_ok=True)
    location = home_release / "archive_base.txt"
    archive_base = Path(location.read_text().strip()) if location.is_file() else base
    assert (
        archive_base.is_dir()
        and archive_base.stat().st_uid == os.getuid()
        and archive_base.stat().st_mode & 0o077 == 0
    )
    dest = archive_base / OUT.name
    dest.mkdir(mode=0o700, parents=True, exist_ok=True)
    names = (
        "input_members membership_sources.csv fits fit_members profiles extension alternative-10-00010 "
        "alternative-12-00020 evidence branches branch-profiles branch-extension predictions delivery templates "
        "inventory.csv mode_ledger.csv mode_status.csv seed_terminal.csv record_terminal.csv diagnostic_crosswalk.csv "
        "branch_bindings.json physical_branches.json host_fixed_sample.json restored restore_queue.json"
    ).split()
    if (OUT / "source_before_format").exists():
        names.append("source_before_format")
    for name in names:
        assert (OUT / name).exists(), name
    stamps = sorted(
        {p for n in names for pattern in ("**/images/*.npz", "**/z/*.npz") for p in (OUT / n).glob(pattern)}
    )
    bundle = dest / "native_stamps.tar"
    seal = dest / "native_stamps.sha256"
    expected = {str(p.relative_to(OUT)): sha(p) for p in stamps}
    if expected:
        tmp = bundle.with_suffix(".partial")
        with tarfile.open(tmp, "w", format=tarfile.GNU_FORMAT) as tar:
            for path in stamps:
                tar.add(path, arcname=str(path.relative_to(OUT)), recursive=False)
        with tarfile.open(tmp, "r|") as tar:
            verified = 0
            for member in tar:
                assert (
                    hashlib.file_digest(tar.extractfile(member), "sha256").hexdigest()
                    == expected[member.name]
                )
                verified += 1
            assert verified == len(expected)
        tmp.replace(bundle)
        seal.write_text("".join(f"{digest}  {key}\n" for key, digest in expected.items()))
    subprocess.run(
        [
            "rsync",
            "-a",
            "--exclude=**/images/*.npz",
            "--exclude=**/z/*.npz",
            *[str(OUT / name) for name in names],
            str(dest) + "/",
        ],
        check=True,
    )
    code = dest / "executed_code"
    code.mkdir(exist_ok=True)
    for source in list(Path("scripts").glob("v16_*.py")) + [
        Path("scripts") / n
        for n in (
            "v15_profiles.py",
            "v15_context.py",
            "v14_post_controls.py",
            "v14_post_photometry.py",
            "v14_closure_cpu.sh",
        )
    ]:
        shutil.copyfile(source, code / source.name)
    # Make archived links usable after a scratch purge.
    for p in dest.rglob("*"):
        if not p.is_symlink():
            continue
        old = Path(os.readlink(p))
        if old.is_relative_to(OUT):
            new = dest / old.relative_to(OUT)
        elif old.is_relative_to(V1):
            new = base / V1.name / old.relative_to(V1)
        else:
            raise ValueError(f"Unexpected link {p}")
        assert new.exists(), new
        p.unlink()
        p.symlink_to(os.path.relpath(new, p.parent))
    registry = read_csv(dest / "membership_sources.csv")
    for digest in {r["sha256"] for r in registry}:
        assert sha(dest / "input_members" / (digest + ".npz")) == digest
    for p in (dest / "evidence").glob("*.json"):
        e = read(p)
        source = Path(e["source"])
        root = (
            dest / source.relative_to(OUT)
            if source.is_relative_to(OUT)
            else base / V1.name / source.relative_to(V1)
        )
        assert sha(root / "members" / (e["number"] + ".npz")) == e["measured"]["member_sha"]
        assert sha(root / "cards" / (e["number"] + ".json")) == e["card_sha"]
    paths = sorted(
        p
        for p in dest.rglob("*")
        if p.is_file() and not p.is_symlink() and p.name not in ("SHA256SUMS", "archive_receipt.json")
    )
    manifest = dest / "SHA256SUMS"
    manifest.write_text("".join(f"{sha(p)}  {p.relative_to(dest)}\n" for p in paths))
    subprocess.run(["sha256sum", "--quiet", "-c", "SHA256SUMS"], cwd=dest, check=True)
    receipt = dict(
        files_verified=len(paths),
        bytes=sum(p.stat().st_size for p in paths),
        sha256_manifest=sha(manifest),
        image_stamps_verified=len(stamps),
        membership_bindings=len(registry),
        recovered_missing_hash_branches=sum(r["legacy_binding"] == "True" for r in registry),
        detailed_evidence_bindings=len(list((dest / "evidence").glob("*.json"))),
    )
    write_json(dest / "archive_receipt.json", receipt)
    write_json(OUT / "delivery/public/archive_receipt.json", receipt)
    if home_release != dest:
        for name in ("science_master.csv", "index.html", "delivery_receipt.json"):
            shutil.copyfile(dest / "delivery/private" / name, home_release / name)
        shutil.copyfile(dest / "archive_receipt.json", home_release / "archive_receipt.json")
        figures = home_release / "figures"
        if not figures.exists():
            figures.symlink_to(dest / "delivery/private/figures")
        assert figures.resolve() == (dest / "delivery/private/figures").resolve()
    print(receipt, flush=True)


if __name__ == "__main__":
    os.umask(0o077)
    p = argparse.ArgumentParser()
    p.add_argument("--inputs-only", action="store_true")
    if p.parse_args().inputs_only:
        bind_inputs()
    else:
        archive()
