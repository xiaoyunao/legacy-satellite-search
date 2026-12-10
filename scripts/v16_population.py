"""Count denominators directly from the frozen known catalogue and the current private table."""

import argparse
import csv

csv.field_size_limit(16 * 1024 * 1024)
import json
from pathlib import Path
import numpy as np


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def main(master, out):
    known = rows(Path("results/v14/census_comparison/known_recovery_summary.csv"))
    known = [r for r in known if r["formal_main_distance"] == r["centre_in_qualified_mask"] == "True"]
    assert len(known) == 67
    cells = []
    for kind, key, bins in (
        ("angular_radius_arcmin", "theta_h_arcmin", [(0, 0.5), (0.5, 1), (1, 4), (4, np.inf)]),
        ("physical_radius_pc", "r_h_pc", [(3, 15), (15, 30), (30, np.inf)]),
    ):
        for lo, hi in bins:
            group = [r for r in known if lo <= float(r[key]) < hi]
            cells.append(
                dict(
                    quantity=kind,
                    lower=lo,
                    upper=hi,
                    eligible=len(group),
                    spatial=sum(r["ordinary_spatial_match"] == "True" for r in group),
                    spatial_DM025=sum(r["retained_dm_within_0p25"] == "True" for r in group),
                )
            )
    for kind in ("old_poor_reference", "population_stress", "not_assessed_here"):
        group = [
            r
            for r in rows(Path("results/v14/science_v1_20261209/known_population_scope.csv"))
            if r["group"] == kind
        ]
        cells.append(
            dict(
                quantity=kind,
                lower="",
                upper="",
                eligible=len(group),
                spatial=sum(r["spatial"] == "True" for r in group),
                spatial_DM025=sum(r["joint"] == "True" for r in group),
            )
        )
    with (out / "known_bins.csv").open("w") as f:
        wr = csv.DictWriter(f, list(cells[0]), lineterminator="\n")
        wr.writeheader()
        wr.writerows(cells)
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    all_rows = rows(master)
    core = [r for r in all_rows if r["assessment"] == "1" and r["science_state"] == "locally_supported"]
    assert len(core) == 67
    new = [r for r in all_rows if r["batch"] == "inventory" and r.get("radius_pc")]
    fig, ax = plt.subplots(1, 3, figsize=(10.8, 3.25), layout="constrained")
    for a, key, label, bins in zip(
        ax,
        ("distance_kpc", "radius_pc", "conditional_MV"),
        ("Distance (kpc)", "Circularized half-light radius (pc)", "Conditional absolute V magnitude"),
        (np.arange(0, 301, 25), [0, 3, 6, 10, 15, 20, 30, 45, 65, 100], np.arange(-6, 5, 0.5)),
    ):
        vals = np.array([json.loads(r[key])[1] if key == "conditional_MV" else float(r[key]) for r in core])
        others = np.asarray(
            [json.loads(r[key])[1] if key == "conditional_MV" else float(r[key]) for r in new]
        )
        total = np.r_[vals, others]
        edges = np.unique(
            np.r_[min(bins[0], np.floor(total.min())), bins, max(bins[-1], np.ceil(total.max()))]
        )
        a.hist(vals, bins=edges, color="#2b6a7f", alpha=0.78, label=f"Reviewed ({len(core)})")
        if len(others):
            a.hist(
                others,
                bins=edges,
                histtype="step",
                color="#9d4823",
                linewidth=1.6,
                label=f"Newly profiled ({len(new)})",
            )
        a.set_xlabel(label)
        a.spines[["top", "right"]].set_visible(False)
    ax[0].legend(fontsize=8, frameon=False)
    ax[0].set_ylabel("Physical positions")
    fig.savefig(out / "physical_sample.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("master", type=Path)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    main(a.master, a.out)
