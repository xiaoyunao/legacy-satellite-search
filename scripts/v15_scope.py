"""Physical scale and luminosity evidence from aggregate product tables."""

import ast
from pathlib import Path
import csv
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path("results/v14")
OUT = ROOT / "science_v1_20261209"


def read(p):
    return list(csv.DictReader(p.open()))


def save(p, rows):
    with p.open("w") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main():
    known = read(ROOT / "census_comparison/known_recovery_summary.csv")
    known = [v for v in known if v["formal_main_distance"] == v["centre_in_qualified_mask"] == "True"]

    def key(n):
        return "".join(s for s in n.lower() if s.isalnum())

    # Fixed published isochrones in Cerny I, Figs 2–14; selection reference, not a measured age.
    labels = {
        "balbinot1": (11.7, -2.2),
        "bliss1": (7, -0.9),
        "delve1": (12.5, -2.2),
        "delve3": (13.5, -2.2),
        "delve4": (13.5, -1.9),
        "delve5": (10, -2.2),
        "delve6": (13.5, -2.2),
        "dracoii": (13.5, -2.2),
        "eridanusiii": (12.5, -2.2),
        "kim1": (13, -2.2),
        "kim3": (9.5, -1.6),
        "koposov1": (7, -0.6),
        "koposov2": (13.5, -2.2),
    }
    table = []
    for v in known:
        code = key(v["name"])
        age, fe = labels.get(code, (None, None))
        table.append(
            dict(
                name=v["name"],
                radius_pc=v["r_h_pc"],
                age_model_Gyr=age,
                FeH_iso=fe,
                group=(
                    "not_assessed_here"
                    if age is None
                    else ("old_poor_reference" if age >= 10 and fe <= -1.8 else "population_stress")
                ),
                spatial=v["ordinary_spatial_match"],
                joint=v["retained_dm_within_0p25"],
            )
        )
    save(OUT / "known_population_scope.csv", table)
    short = read(OUT / "shortlist_anonymous.csv")
    fig, axes = plt.subplots(1, 2, figsize=(9, 4), layout="constrained")
    ax = axes[0]
    for flag, symbol, colour, label in [
        ("True", "o", "#416a94", "known, recovered"),
        ("False", "x", "#a1a1a1", "known, missed"),
    ]:
        rr = [r for r in known if r["ordinary_spatial_match"] == flag]
        ax.scatter(
            [float(r["D_kpc"]) for r in rr],
            [float(r["theta_h_arcmin"]) * 60 for r in rr],
            s=15,
            marker=symbol,
            c=colour,
            label=label,
        )
    ax.scatter(
        [float(r["distance_kpc"]) for r in short],
        [float(r["rh_arcmin"]) * 60 for r in short],
        marker="D",
        s=23,
        facecolors="none",
        edgecolors="#9e412c",
        label="gr shortlist",
    )
    D = np.geomspace(18, 158, 90)
    for pc in (3, 15, 30):
        ax.plot(D, 206.265 * pc / D, "--", lw=0.7, color="grey")
        ax.text(157, 206.265 * pc / 157, str(pc) + " pc", fontsize=7, ha="right", va="bottom")
    for y0, label in [(30, "A 0.5′"), (21, "C 0.35′"), (10, "grid 10″")]:
        ax.axhline(y0, lw=0.7, color="#774e74", alpha=0.6)
        ax.text(
            0.01,
            y0 * 1.03,
            label,
            fontsize=7,
            transform=ax.get_yaxis_transform(),
            bbox=dict(fc="white", ec="none", pad=0.5),
        )
    ax.set(
        xscale="log",
        yscale="log",
        xlabel="Heliocentric distance (kpc)",
        ylabel="Circularized angular half-light radius (arcsec)",
    )
    ax.set_xticks([20, 30, 50, 100, 150], labels=["20", "30", "50", "100", "150"])
    ax.minorticks_off()
    ax.legend(fontsize=7)
    ax = axes[1]
    ax.scatter(
        [float(r["M_V"]) for r in known],
        [float(r["r_h_pc"]) for r in known],
        s=10,
        c="#a6b1bc",
        label="known reference",
    )
    for i, r in enumerate(short):
        if not r["MV"]:
            continue
        v = ast.literal_eval(r["MV"])
        rr = float(r["rh_pc"])
        ax.errorbar(
            v[1],
            rr,
            xerr=np.array([[v[1] - v[0]], [v[2] - v[1]]]),
            fmt="D",
            ms=3,
            color="#a5513b",
            alpha=0.8,
            label="conditional LS profiles" if i == 0 else None,
        )
    ax.set(
        xlabel="Johnson V absolute magnitude", ylabel="Circularized half-light radius (pc)", yscale="log"
    )
    ax.invert_xaxis()
    ax.legend(fontsize=7)
    fig.savefig(OUT / "physical_scope.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
