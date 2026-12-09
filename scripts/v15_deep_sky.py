"""Extend the ten selected comparisons on the original disjoint control lattice."""

from concurrent.futures import ProcessPoolExecutor
from scripts.v15_candidate import OUT, read, bindings
from scripts.v14_post_controls import matches
from ls_satsearch.run import write_json


def run(row):
    n = row["number"]
    old = read(OUT / "joint" / (n + ".json"))
    if old["matches"] <= 32:
        result = old
    else:
        result = matches(row, dual=True, max_regions=128)
        assert result["control_scores"][: old["N"]] == old["control_scores"]
    write_json(OUT / "extended" / (n + ".json"), result)


if __name__ == "__main__":
    (OUT / "extended").mkdir(exist_ok=True)
    b = bindings()
    chosen = read(OUT / "shortlist_ids.json")["chosen"]
    with ProcessPoolExecutor(2) as pool:
        list(pool.map(run, [b[n] for n in chosen]))
