"""Measure the common profile and membership specification for every locally supported row."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from scripts import v15_profiles, v15_colors
from scripts.v15_candidate import OUT as V1, read, bindings
from scripts.v16_entry import OUT
from ls_satsearch.run import read_csv, write_json, sha


def run(row):
    n = row["number"]
    if (V1 / "cards" / (n + ".json")).exists():
        return "reused"
    target = OUT / "profiles"
    for folder in ("members", "images", "z", "cards", "grids", "colors"):
        (target / folder).mkdir(exist_ok=True, parents=True)
    v15_profiles.OUT = target
    v15_colors.OUT = target
    v15_profiles.profiles(row)
    card = read(target / "cards" / (n + ".json"))
    assert sha(target / "members" / (n + ".npz")) == card["member_sha"]
    if not (target / "colors" / (n + ".json")).exists():
        write_json(target / "colors" / (n + ".json"), v15_colors.measure(row))
    return "measured"


def queue():
    master = read_csv(V1 / "delivery/private/science_master.csv")
    return [
        r["number"]
        for r in master
        if r["assessment"] == "1"
        and r["science_state"]
        in ("locally_supported", "alternative_explanation_priority", "deep_imaging_priority")
    ]


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--pilot", action="store_true")
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    dest = OUT / "profiles"
    dest.mkdir(parents=True, exist_ok=True)
    for name in ("local", "joint", "sdss.dat"):
        if not (dest / name).exists():
            (dest / name).symlink_to(V1 / name)
    nums = queue()
    assert len(nums) == 67
    if args.pilot:
        nums = [n for n in nums if not (V1 / "cards" / (n + ".json")).exists()][:2]
    rows = bindings()
    with ProcessPoolExecutor(args.workers) as pool:
        for n, st in zip(nums, pool.map(run, [rows[n] for n in nums])):
            print(n, st, flush=True)
