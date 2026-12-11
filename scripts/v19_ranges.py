"""Extend empirically truncated posterior grids while preserving the first fit."""

import sys
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from scripts.v19_fit import one
from scripts.v19_inventory import MASTER
from scripts.v18_objects import PAST, ARCHIVE, archive_binding, read, read_csv


def main(out):
    extended = out / "extended"
    extended.mkdir(exist_ok=True)
    for name in ("fits", "stars"):
        (extended / name).mkdir(exist_ok=True)
    groups = read(out / "mapping.json")
    rows = {r["number"]: r for r in read_csv(MASTER)}
    ix = {r["number"]: r for r in read(ARCHIVE / "branch_bindings.json")}
    for f in ("bindings.private.json", "screen.private.json"):
        ix.update((r["number"], r) for r in read(PAST / f))
    jobs = []
    for f in sorted((out / "objects").glob("*.json")):
        e = read(f)["evidence"]
        w = e["joint_mass"]
        dm = e["nodes"]
        radius = e["bounds"][0] > 0.25
        if max(w[0], w[-1]) < 0.08 and not radius:
            continue
        g = groups[f.stem]
        jobs.append(
            (
                f.stem,
                [rows[n] for n in g["aliases"]],
                archive_binding(rows[g["anchor"]], ix),
                extended,
                (
                    dm[0] - (2 if w[0] >= 0.08 else 0),
                    dm[-1] + (1.5 if w[-1] >= 0.08 else 0),
                    radius,
                ),
            )
        )
    with ProcessPoolExecutor(2) as pool:
        for result in pool.map(one, jobs):
            print(*result, flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
