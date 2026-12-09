"""Joint gr sky comparisons on the private, receipt-bound review population."""

import sys
from concurrent.futures import ProcessPoolExecutor
from scripts.v14_post_review import OUT as OLD, read
from scripts.v14_post_controls import matches
from ls_satsearch.run import write_json

OUT = OLD.parent / "science_v1_20261209"


def bindings():
    return {r["number"]: r for f in ("bindings.private.json", "screen.private.json") for r in read(OLD / f)}


def run(args):
    row, stage = args
    key = row["number"]
    dest = OUT / stage / (key + ".json")
    if dest.exists():
        return
    result = matches(row, dual=True)
    if stage == "pilot":
        saved = OLD / "controls" / (key + ".json")
        base = read(saved) if saved.exists() else matches(row)
        result["g_only"] = {k: base[k] for k in ("N", "k", "score", "tail")}
    if key == "65":
        result["host_matched"] = matches(row, dual=True, host=True)
    write_json(dest, result)
    print(key, result["N"], result["k"], flush=True)


if __name__ == "__main__":
    stage = sys.argv[1]
    plan = read(OUT / "plan.json")
    rows = bindings()
    (OUT / stage).mkdir(exist_ok=True)
    nums = plan["pilot"] if stage == "pilot" else plan["eligible"]
    if stage == "joint":
        for k in nums:
            p = OUT / "pilot" / (k + ".json")
            if p.exists():
                write_json(OUT / stage / (k + ".json"), read(p))
    with ProcessPoolExecutor(int(sys.argv[2])) as pool:
        list(pool.map(run, [(rows[k], stage) for k in nums]))
