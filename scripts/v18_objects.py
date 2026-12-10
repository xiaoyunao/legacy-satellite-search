"""Run the post-review measurements on the sealed set, with per-object checkpoints."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import json
import os
import time

import numpy as np
from ls_satsearch.run import read_csv, sha, write_json
from scripts.v14_post_review import DATA, read
from scripts.v17_catalog import ARCHIVE, HOME
from scripts.v18_inference import process

PAST = DATA / "runs/v14/post_review_20261209"
LABELS = ARCHIVE.parent / "post_review_analysis_20261210/labels"
MIGRATION = HOME / "science_v1_20261209"


def archive_binding(row, indexed):
    n = row["number"]
    tag = row["primary_characterization_mode"]
    binding = indexed.get(tag) or indexed.get(n)
    if binding is None:
        same = [
            b
            for b in indexed.values()
            if b["scan_hash"] == row["scan_hash"]
            and b["member_hash"] == row["membership_hash"]
        ]
        if same:
            binding = same[0]
    if binding is None:
        raise ValueError("No archived fit binding")
    if sha(Path(binding["scan"])) != binding["scan_hash"]:
        raise ValueError("Archived scan SHA mismatch")
    return binding


def run(task):
    row, binding, dest = task
    n = row["number"]
    path = dest / "objects" / (n + ".json")
    if path.is_file():
        return n, read(path)["status"]
    start = time.monotonic()
    try:
        if not binding:
            raise ValueError("No archived fit binding")
        result, members = process(row, binding, ARCHIVE, MIGRATION)
        mem = dest / "members" / (n + ".npz")
        np.savez_compressed(mem, **members)
        result["members_sha256"] = sha(mem)
    except (OSError, ValueError, KeyError) as exc:
        result = dict(
            status="input_or_model_limited", reason=f"{type(exc).__name__}: {exc}"
        )
    result.update(
        id=n,
        seconds=time.monotonic() - start,
        job=os.environ["SLURM_JOB_ID"],
        scan_sha256=binding["scan_hash"] if binding else None,
    )
    write_json(path, result)
    return n, result["status"]


def main(dest, pilot=False, workers=1):
    snapshot = read(LABELS / "label_snapshot.json")
    assert sha(LABELS / "science_master.csv") == snapshot["labelled_catalog"]
    rows = [
        r for r in read_csv(LABELS / "science_master.csv") if r["assessment"] == "1"
    ]
    assert len(rows) == 163
    indexed = {b["number"]: b for b in read(ARCHIVE / "branch_bindings.json")}
    for file in ("bindings.private.json", "screen.private.json"):
        indexed.update((b["number"], b) for b in read(PAST / file))
    if pilot:
        old = [
            r["number"] for r in rows if r["science_state"] == "known_positive_control"
        ]
        new = next(
            r["number"]
            for r in rows
            if r["catalog_disposition"] == "remaining_assessment"
        )
        ids = {
            *old,
            new,
            "65",
            next(
                r["number"]
                for r in rows
                if r["science_state"] == "limited_local_evidence"
            ),
        }
        rows = [r for r in rows if r["number"] in ids]
    for folder in ("objects", "members"):
        (dest / folder).mkdir(exist_ok=True, parents=True)
    tasks = []
    for row in rows:
        try:
            binding = archive_binding(row, indexed)
        except (ValueError, OSError):
            binding = None
        tasks.append((row, binding, dest))
    with ProcessPoolExecutor(workers) as pool:
        for n, s in pool.map(run, tasks):
            print(n, s, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("dest", type=Path)
    p.add_argument("--pilot", action="store_true")
    p.add_argument("--workers", type=int, default=2)
    main(**vars(p.parse_args()))
