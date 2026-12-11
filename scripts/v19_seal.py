"""Seal the reproducibility record privately and reclaim verified scratch replicas."""

import hashlib, json, os, shutil, sys
from pathlib import Path
from scripts.v19_storage import digest
from scripts.v19_inventory import PREV, MASTER, DIGEST
from scripts.v18_objects import read, write_json


def seal(out):
    dest = PREV.parent / "confirmation_20261211"
    dest.mkdir(exist_ok=True, mode=0o700)
    os.chmod(dest, 0o700)
    if digest(MASTER) != DIGEST:
        raise ValueError("frozen predecessor changed")
    check = read(out / "checks/final_grid.json")
    if len(check) != 139 or len(list((out / "injections").glob("*.json"))) != 11:
        raise ValueError("analysis incomplete")
    manifest = dest / "archive_manifest.json"
    if manifest.is_file():
        records = read(manifest)["files"]
        for r in records:
            if digest(dest / r["path"]) != r["sha256"]:
                raise ValueError(r["path"])
        if (dest / "storage_receipt.json").exists():
            return
        cleanup(out, dest, manifest, records)
        return
    names = (
        "fits",
        "stars",
        "motion",
        "phot",
        "pixels",
        "native",
        "spectra",
        "injections",
        "transfer",
        "transfer2",
        "photometry",
        "objects",
        "checks",
        "first_grid",
        "delivery",
    )
    files = [
        f
        for name in names
        for f in sorted((out / name).rglob("*"))
        if f.is_file() and not f.is_symlink()
    ]
    files.extend(
        f
        for f in sorted(out.iterdir())
        if f.is_file() and not f.name.startswith("seal-")
    )
    files.extend(
        f
        for f in sorted((out / "controlfields").rglob("*"))
        if f.is_file() and not f.is_symlink()
    )
    proof = []
    for f in files:
        rel = f.relative_to(out)
        t = dest / rel
        t.parent.mkdir(parents=True, exist_ok=True, mode=0o700)
        h = digest(f)
        if not t.exists() or digest(t) != h:
            temp = t.with_name(t.name + ".part")
            shutil.copyfile(f, temp)
            os.chmod(temp, 0o600)
            if digest(temp) != h:
                raise ValueError(rel)
            temp.replace(t)
        proof.append(dict(path=str(rel), bytes=f.stat().st_size, sha256=h))
    write_json(
        manifest,
        dict(previous_ledger_sha256=DIGEST, previous_ledger=str(MASTER), files=proof),
    )
    cleanup(out, dest, manifest, proof)


def cleanup(out, dest, manifest, proof):
    # Keep small tables and scientific fits in the working tree. The sealed archive
    # owns the sole online copy of downloaded image replicas after verification.
    freed = 0
    count = 0
    for r in proof:
        rel = Path(r["path"])
        if rel.parts[0] not in {"pixels", "transfer", "transfer2"} or not (
            rel.name.endswith(".gz") or rel.name.endswith(".fits")
        ):
            continue
        f = out / rel
        if (
            f.exists()
            and digest(dest / rel) == r["sha256"]
            and digest(f) == r["sha256"]
        ):
            freed += f.stat().st_blocks * 512
            f.unlink()
            count += 1
    # Temporary replay caches can be identified from their checked production inputs.
    scratch = 0
    for tmp in out.glob("tmp*"):
        if not tmp.is_dir() or tmp.is_symlink():
            continue
        caches = list((tmp / "cache").glob("v13_select*"))
        if len(caches) != 3 or any(not (c / "inputs.json").exists() for c in caches):
            continue
        if {f.name for f in tmp.iterdir()} != {"cache", "resources"} or not (
            tmp / "resources"
        ).is_symlink():
            continue
        scratch += sum(
            f.stat().st_blocks * 512 for c in caches for f in c.iterdir() if f.is_file()
        )
        shutil.rmtree(tmp)
    write_json(
        dest / "storage_receipt.json",
        dict(
            verified_files=len(proof),
            manifest_hash=digest(manifest),
            downloaded_copies_removed=count,
            allocated_bytes_reclaimed=freed,
            replay_temporary_bytes=scratch,
            old_product_bytes=read(out / "cleanup.json")["bytes_reclaimed"],
        ),
    )


if __name__ == "__main__":
    seal(Path(sys.argv[1]))
