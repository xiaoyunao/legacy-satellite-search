"""Converge the fixed-position outputs and verify all candidate/photometry bindings."""

from pathlib import Path
import sys
from concurrent.futures import ThreadPoolExecutor
from scripts.v18_objects import read, write_json
from scripts import (
    v19_motion,
    v19_phot,
    v19_native,
    v19_catalog,
    v19_ranges,
    v19_adopt_ranges,
    v19_gates,
    v19_figures,
    v19_checks,
    v19_controlfields,
)


def run(out):
    groups = read(out / "mapping.json")
    if len(list((out / "fits").glob("*.json"))) != 144:
        raise ValueError("Incomplete fixed-position fits")
    v19_gates.gates(out)

    def imaging():
        v19_native.main(out)
        v19_phot.main(out)

    with ThreadPoolExecutor(2) as p:
        phot = p.submit(imaging)
        v19_motion.main(out)
        phot.result()
    v19_catalog.main(out)
    missing = [k for k in groups if not (out / "objects" / (k + ".json")).is_file()]
    if missing:
        raise ValueError("Unmeasured objects: " + ",".join(missing))
    v19_ranges.main(out)
    v19_adopt_ranges.main(out)
    with ThreadPoolExecutor(2) as p:
        phot = p.submit(v19_phot.main, out)
        v19_motion.main(out)
        phot.result()
    v19_catalog.main(out)
    v19_checks.main(out)
    v19_controlfields.main(out, "measure")
    v19_figures.main(out)
    check = {}
    for k, g in groups.items():
        obj = read(out / "objects" / (k + ".json"))
        e = obj["evidence"]
        assert set(e["raw_aliases"]) == set(g["aliases"])
        assert abs(sum(x["mass"] for x in e["modes"]) - 1) < 1.0e-6
        assert len(e["nodes"]) == len(e["astrometry"]["astrometric_log_factor"])
        check[k] = dict(
            missing_verified_contributors=e["common_union"][1] - e["common_union"][0],
            dm_edge_mass=e["bounds"][1],
            radius_edge_mass=e["bounds"][0],
            extended=(out / "first_grid" / (k + ".adopted")).exists(),
        )
    write_json(out / "checks/final_grid.json", check)


if __name__ == "__main__":
    run(Path(sys.argv[1]))
