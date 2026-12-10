"""Check actual review-code hashes for every historical configuration in the missing-seed inventory."""

import argparse
import ast
from collections import Counter
from pathlib import Path
import csv
import hashlib
import json
import subprocess


def main(path, dest):
    versions = json.loads(Path("results/v14/science_v1_20261209/baseline/versions.json").read_text())
    with path.open() as f:
        counts = Counter(versions[r["scan_version"]]["code"]["review.py"] for r in csv.DictReader(f))
    found = {}
    rel = "src/ls_satsearch/review.py"
    blobs = subprocess.check_output(["git", "rev-list", "--objects", "--all", "--", rel], text=True)
    for line in blobs.splitlines():
        if not line.endswith(" " + rel):
            continue
        blob = line.split()[0]
        src = subprocess.check_output(["git", "cat-file", "blob", blob])
        h = hashlib.sha256(src).hexdigest()
        if h not in counts:
            continue
        fit = next(n for n in ast.parse(src).body if getattr(n, "name", "") == "fit_at_peak")
        loops = {
            ast.unparse(n.target): ast.literal_eval(n.iter)
            for n in ast.walk(fit)
            if isinstance(n, ast.For) and isinstance(n.target, ast.Name) and n.target.id in ("d", "r")
        }
        assert loops == dict(d=(-0.25, 0, 0.25), r=(0.7, 1.0, 1.4)), loops
        found[h] = dict(
            git_blob=blob,
            registered_missing_seeds=counts[h],
            dm_offsets=loops["d"],
            radius_factors=loops["r"],
        )
    assert set(found) == set(counts) and sum(counts.values()) == 2514
    dest.write_text(json.dumps(found, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("inventory", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    main(args.inventory, args.output)
