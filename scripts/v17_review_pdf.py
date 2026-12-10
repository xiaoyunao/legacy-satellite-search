"""Render only the sealed DR11 assessment list with the approved N-supplement adapter."""

import argparse
import hashlib
import json
import os
import shutil
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

from scripts.v14_post_pages import render, make_pdf, verify_pdf, get_data_path
from scripts import v14_post_photometry as photometry
from ls_satsearch.data import select
from ls_satsearch.run import field_cache
from scripts.v14_double_review import STYLES
from scripts.v17_catalog import ARCHIVE, HOME, TAG, read
from ls_satsearch.run import read_csv, sha, write_json

MANIFEST = "ae2cbde8049932e73dedd291ecb969a3d6d469572b5d510be926f84460a6dfa5"
ORDER = "8a000cf63944a5ee459499d47a4ab2e5409b085796fabbce87def45baa2e5945"


def bind_field_inputs(staging, tasks):
    """Read accepted caches; repack missing ones from the same on-site survey products."""
    survey = Path(os.environ["LS_DR11_ROOT"])
    original = photometry.DATA
    cache = staging / "cache"
    cache.mkdir(parents=True, exist_ok=True)
    if not (staging / "resources").is_symlink():
        (staging / "resources").symlink_to(original / "resources", target_is_directory=True)
    receipts = {}
    for row in tasks:
        digest = row["scan_hash"]
        if digest in receipts:
            continue
        path = Path(row["scan"])
        assert sha(path) == digest
        scan = read(path)
        spec, cfg = scan["field"], scan["config"]
        try:
            _, raw, area, info = field_cache(survey, original, spec, cfg, None, cache_only=True)
        except FileNotFoundError:
            print("Restoring archived sweep rows and WCS mask for", spec["id"], flush=True)
            field, raw, area, info = field_cache(survey, staging, spec, cfg, None)
            if info != scan["inputs"]:
                raise ValueError(f'Historical input provenance mismatch for {spec["id"]}')
            _, counts, _, _, _ = select(raw, field, area, cfg)
            if any(value != scan["cutflow"].get(key) for key, value in counts.items()):
                raise ValueError(f'Historical selection counts differ for {spec["id"]}')
            _, mapped, support, _ = field_cache(survey, staging, spec, cfg, None, cache_only=True)
            receipts[digest] = dict(field=spec["id"], restored=True, cutflow_verified=True,
                                    catalog_sha256=sha(Path(mapped.filename)),
                                    coverage_sha256=sha(Path(support.filename)))
        else:
            if info != scan["inputs"] or len(raw) != scan["cutflow"]["raw"]:
                raise ValueError(f'Historical cache mismatch for {spec["id"]}')
            source = Path(raw.filename).parent
            link = cache / source.name
            if not link.exists():
                link.symlink_to(source, target_is_directory=True)
            receipts[digest] = dict(field=spec["id"], restored=False)
        del raw, area
    return receipts


def use_cache(path):
    photometry.DATA = path


def build(dest):
    root = HOME / TAG
    assert sha(root / "manifest.json") == MANIFEST
    seal = read(root / "manifest.json")
    form = root / "remaining_assessment.csv"
    master = root / "science_master.csv"
    for path in (form, master):
        assert sha(path) == seal["files"][path.name]
    ids = [r["number"] for r in read_csv(form)]
    assert ids == seal["ids"] and len(ids) == len(set(ids)) == 48
    assert hashlib.sha256(("\n".join(ids) + "\n").encode()).hexdigest() == ORDER
    assert list(STYLES.items()) == [("wide", (1.5, 1.62)), ("core", (0.5, 0.5))]
    catalog = {r["number"]: r for r in read_csv(master)}
    bindings = {b["number"]: b for b in read(ARCHIVE / "branch_bindings.json")}
    tasks = []
    sources = []
    for n in ids:
        r = catalog[n]
        branch = r["primary_characterization_mode"]
        assert branch in json.loads(r["qualifying_branches"]) and not r["assessment"]
        b = bindings[branch]
        mode = b["mode"]
        assert (
            r["membership_hash"] == b["member_hash"]
            and r["scan_hash"] == b["scan_hash"]
        )
        for entry, field in (
            ("dm", "fit_dm"),
            ("rh_arcmin", "fit_rh_arcmin"),
            ("ra_deg", "fit_ra_deg"),
            ("dec_deg", "fit_dec_deg"),
            ("C_TS", "ts"),
        ):
            assert float(r[entry]) == float(mode[field])
        scan = read(Path(b["scan"]))
        tasks.append(
            dict(
                b,
                number=n,
                member=str(ARCHIVE / "input_members" / (b["member_hash"] + ".npz")),
            )
        )
        sources.append(
            dict(
                object_id=n,
                entry_mode=branch,
                template_sha256=scan["model_sha256"],
                config_sha256=hashlib.sha256(
                    json.dumps(scan["config"], sort_keys=True).encode()
                ).hexdigest(),
            )
        )
    dest.mkdir(parents=True, exist_ok=True)
    staging = dest / "field_inputs"
    cache_receipts = bind_field_inputs(staging, tasks)
    with TemporaryDirectory(dir=dest) as tmp:
        tmp = Path(tmp)
        with ProcessPoolExecutor(2, initializer=use_cache, initargs=(staging,)) as pool:
            output = []
            for page in pool.map(render, [(tmp, row) for row in tasks], chunksize=1):
                output.append(page)
                print("Rendered", len(output), "of", len(ids), flush=True)
        pages, checks = zip(*output)
        pdf = tmp / "remaining_review.pdf"
        make_pdf(pdf, pages, Path(get_data_path()) / "fonts/ttf/DejaVuSans.ttf")
        proof = verify_pdf(pdf, pages)
        assert (proof["pages"], proof["images"]) == (48, 96)
        for src, check in zip(sources, checks, strict=True):
            assert src["object_id"] == check["number"]
            src.update(check)
        receipt = dict(
            selection_release=TAG,
            selection_manifest_sha256=MANIFEST,
            ordered_id_sha256=ORDER,
            csv_sha256=sha(form),
            styles=STYLES,
            proof=proof,
            job=os.environ["SLURM_JOB_ID"],
            sources=sources,
            field_inputs=cache_receipts,
            renderer_files={
                p: sha(Path(p))
                for p in (
                    "scripts/v17_review_pdf.py",
                    "scripts/v14_post_pages.py",
                    "scripts/v14_double_review.py",
                    "scripts/v14_double_pdf.py",
                    "src/ls_satsearch/paper_diagnostic.py",
                    "scripts/v14_post_photometry.py",
                )
            },
        )
        write_json(tmp / "presentation_receipt.json", receipt)
        for path in (pdf, tmp / "presentation_receipt.json"):
            path.replace(dest / path.name)
    if (dest / form.name).exists():
        assert sha(dest / form.name) == sha(form)
    else:
        shutil.copyfile(form, dest / form.name)
    shutil.rmtree(staging)
    print(proof, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("destination", type=Path)
    build(p.parse_args().destination)
