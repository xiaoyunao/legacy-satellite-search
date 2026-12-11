"""Render fixed-target evidence and archive interpretations without exporting star tables."""

from pathlib import Path
import json, sys, gzip
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter1d
from matplotlib.backends.backend_pdf import PdfPages
from scripts.v18_objects import (
    ARCHIVE,
    MIGRATION,
    PAST,
    archive_binding,
    read,
    read_csv,
)
from scripts.v18_inference import models
from scripts.v19_inventory import MASTER
from astropy.coordinates import SkyCoord
from astropy import units as u

CASES = [
    "010",
    "014",
    "019",
    "022",
    "035",
    "040",
    "049",
    "076",
    "086",
    "095",
    "096",
    "104",
    "115",
    "127",
    "137",
]


def main(out):
    base = out / "delivery"
    base.mkdir(exist_ok=True)
    dest = base / "figures"
    dest.mkdir(exist_ok=True)
    rows = {r["number"]: r for r in read_csv(MASTER)}
    groups = read(out / "mapping.json")
    idx = {b["number"]: b for b in read(ARCHIVE / "branch_bindings.json")}
    for fn in ("bindings.private.json", "screen.private.json"):
        idx.update((b["number"], b) for b in read(PAST / fn))
    plt.rcParams.update(
        {
            "font.size": 8,
            "font.family": "DejaVu Sans",
            "axes.spines.right": False,
            "axes.spines.top": False,
        }
    )
    for suffix in CASES:
        cid = "DR11-C" + suffix
        path = out / "objects" / (cid + ".json")
        if not path.exists():
            continue
        item = read(path)
        r = item["row"]
        e = item["evidence"]
        mp = groups[cid]
        native = rows[mp["anchor"]]
        scan = read(archive_binding(native, idx)["scan"])
        _, model, _ = next(models(scan, ARCHIVE, MIGRATION))
        iso, _, _ = model
        peaks = [v["peak_dm"] for v in e["modes"][:2]]
        with np.load(out / "stars" / (cid + ".npz")) as star:
            co = star["ra_dec"]
            gr = star["gr"]
            i = np.argmin(abs(star["distance_nodes"] - peaks[0]))
            pr = star["membership_by_dm"][i].copy()
            si = {tuple(k): j for j, k in enumerate(star["source_id"])}
        mot = e["astrometry"]
        if (out / "motion" / (cid + ".npz")).is_file():
            with np.load(out / "motion" / (cid + ".npz")) as a:
                pr = a["p_after_colours"][i].copy()
        for j, k in enumerate(mot.get("used_ids", [])):
            pr[si[tuple(k)]] = mot["posterior"][i][j]
        for k in mot.get("excluded_ids", []):
            pr[si[tuple(k)]] = 0
        x = (
            ((co[:, 0] - r["ra_deg"] + 180) % 360 - 180)
            * 60
            * np.cos(np.deg2rad(r["dec_deg"]))
        )
        y = (co[:, 1] - r["dec_deg"]) * 60
        theta = e["modes"][0]["theta"][1]
        d = np.hypot(x, y)
        o = np.argsort(pr)
        fig, axes = plt.subplots(1, 3, figsize=(8.5, 2.85), layout="constrained")
        a, b, c = axes
        sel = d <= max(2.0, 2.5 * theta)
        off = d > np.quantile(d, 0.7)
        a.scatter(
            *(np.array([gr[:, 0] - gr[:, 1], gr[:, 0]])[:, off]),
            s=3,
            c=".80",
            alpha=0.65,
            label="Outer field",
        )
        sel = o[sel[o]]
        a.scatter(
            gr[sel, 0] - gr[sel, 1],
            gr[sel, 0],
            c=pr[sel],
            cmap="viridis",
            vmin=0,
            vmax=1,
            s=11,
            edgecolors="none",
        )
        for j, dm in enumerate(peaks):
            for start, end in zip(
                [0] + list(np.flatnonzero(abs(np.diff(iso[:, 0])) > 1.4) + 1),
                list(np.flatnonzero(abs(np.diff(iso[:, 0])) > 1.4) + 1) + [len(iso)],
            ):
                q = iso[start:end]
                a.plot(
                    q[:, 0] - q[:, 1],
                    q[:, 0] + dm,
                    color=["#ab383b", "#3685a8"][j],
                    lw=1,
                    ls=["-", "--"][j],
                )
        a.set(
            xlim=(-0.45, 1.05),
            ylim=(24, 16),
            xlabel="Dereddened g − r (mag)",
            ylabel="Dereddened g (mag)",
            title=cid + "  |  " + r["review_aliases"],
        )
        a.legend(fontsize=6)
        p = b.scatter(
            x[o], y[o], c=pr[o], cmap="viridis", s=7, vmin=0, vmax=1, edgecolors="none"
        )
        b.set_aspect("equal")
        lim = min(12, max(3, 4 * theta))
        b.set(
            xlim=(-lim, lim),
            ylim=(-lim, lim),
            xlabel="East (arcmin)",
            ylabel="North (arcmin)",
            title="Selected sources",
        )
        fig.colorbar(p, ax=b, label="Membership", fraction=0.046)
        c.plot(e["nodes"], e["gr_mass"], color=".45", label="Native gr")
        c.plot(e["nodes"], e["joint_mass"], color="#823b5a", label="Updated")
        c.set(
            xlabel="Distance modulus (mag)",
            ylabel="Probability per 0.25 mag",
            title="Distance solutions",
        )
        c.legend(fontsize=7)
        fig.savefig(dest / (cid + ".pdf"))
        plt.close(fig)
    from scripts.v19_external_figure import make

    make(out, dest)
    targets = read(out / "spectra/targets.json")
    with PdfPages(dest / "spectra.pdf") as pdf:
        fig, axes = plt.subplots(3, 2, figsize=(8, 6.1), layout="constrained")
        picks = []
        for alias in ("B463257079f93", "S04", "S11", "S19", "S24"):
            picks.extend(
                t for t in targets if any(m["alias"] == alias for m in t["matches"])
            )
        picks = list({t["target"]: t for t in picks + targets}.values())
        for i, t in enumerate(picks):
            if i and i % 6 == 0:
                pdf.savefig(fig)
                plt.close(fig)
                fig, axes = plt.subplots(3, 2, figsize=(8, 6.1), layout="constrained")
            ax = axes.flat[i % 6]
            with np.load(out / "spectra" / (str(t["target"]) + ".npz")) as data:
                for band in "BRZ":
                    wave, flux, iv = data[band]
                    w = gaussian_filter1d(iv, 4)
                    keep = w > 0
                    ax.plot(
                        wave[keep],
                        (gaussian_filter1d(flux * iv, 4)[keep] / w[keep]),
                        lw=0.35,
                        color={"B": "#455f95", "R": "#964746", "Z": "#a87a3f"}[band],
                    )
            a = t["matches"][0]
            sid = next(
                (k for k, v in groups.items() if a["alias"] in v["aliases"]),
                "Comparison field",
            )
            ax.set_title(f"{sid}   {t['SPECTYPE']}   z={t['Z']:.4f}")
            ax.set_xlabel("Observed wavelength (Å)")
            ax.set_ylabel("Flux density")
        for ax in axes.flat[(len(picks) - 1) % 6 + 1 :]:
            ax.set_axis_off()
        pdf.savefig(fig)
        plt.close(fig)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
