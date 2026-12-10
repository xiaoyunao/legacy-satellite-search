"""Recover only the missing historical field inputs needed by the fixed sample."""

from concurrent.futures import ProcessPoolExecutor
from collections import defaultdict
import argparse
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np

from ls_satsearch.data import select
from ls_satsearch.run import field_cache, read_csv, sha, write_json
from scripts import v14_post_photometry as photometry
from scripts.v14_post_review import DATA, read
from scripts.v17_catalog import ARCHIVE
from scripts.v18_objects import LABELS, PAST, archive_binding, run


def recover(task):
    dest, target, rows = task
    os.environ["SLURM_CPUS_PER_TASK"] = "3"
    first = rows[0][1]
    root = Path(os.environ["LS_DR11_ROOT"])
    scan = read(first["scan"])
    spec, cfg = scan["field"], scan["config"]
    with TemporaryDirectory(prefix="restore-", dir=dest) as temp:
        stage = Path(temp)
        (stage / "resources").symlink_to(DATA / "resources")
        field, raw, area, info = field_cache(root, stage, spec, cfg, None)
        assert scan["inputs"] == info
        _, counts, *_ = select(raw, field, area, cfg)
        assert all(scan["cutflow"][k] == v for k, v in counts.items())
        del raw, area
        photometry.DATA = stage
        for r, b in rows:
            final = dest / "objects" / (r["number"] + ".json")
            n, status = run((r, b, target))
            p = target / "objects" / (n + ".json")
            result = read(p)
            if status == "measured":
                (target / "members" / (n + ".npz")).replace(
                    dest / "members" / (n + ".npz")
                )
            result["historical_input_recovery"] = dict(
                exact_input_manifest=True, original_cutflow=True
            )
            write_json(final, result)
            p.unlink()
            print(n, status, flush=True)
        photometry.DATA = DATA


def main(dest, workers):
    target = dest / "retried"
    for p in ("members", "objects"):
        (target / p).mkdir(parents=True, exist_ok=True)
    lookup = {b["number"]: b for b in read(ARCHIVE / "branch_bindings.json")}
    for p in ("bindings.private.json", "screen.private.json"):
        lookup.update((b["number"], b) for b in read(PAST / p))
    catalogue = read_csv(LABELS / "science_master.csv")
    groups = defaultdict(list)
    for row in catalogue:
        p = dest / "objects" / (row["number"] + ".json")
        if not p.exists():
            continue
        result = read(p)
        if "catalog.npy" not in result.get("reason", ""):
            continue
        b = archive_binding(row, lookup)
        groups[b["scan_hash"]].append((row, b))
    # Each temporary input is scoped to a field. Report a provenance mismatch and
    # retain the original unavailable state while unrelated fields finish.
    with ProcessPoolExecutor(workers) as pool:
        futures = {
            pool.submit(recover, (dest, target, rows)): digest
            for digest, rows in groups.items()
        }
        for f, digest in futures.items():
            try:
                f.result()
            except (OSError, ValueError, AssertionError) as error:
                print(
                    "restoration unavailable",
                    digest,
                    type(error).__name__,
                    str(error),
                    flush=True,
                )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("dest", type=Path)
    p.add_argument("--workers", type=int, default=3)
    main(**vars(p.parse_args()))
