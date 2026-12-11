"""Plots and measurements for the candidate and selection sections."""

from pathlib import Path
import json
from collections import Counter
import numpy as np
from matplotlib import pyplot as plt


def checks(src, evid, items):
    from scripts.v19_paper import graphic, plot_fig, tex

    lines = []
    file = evid / "validation.json"
    if file.is_file():
        ctrl = json.loads(file.read_bytes())
        lines.append(r"\subsection{Positive and negative comparison fields}")
        for c, v in ctrl.items():
            lines.append(
                f"{tex(v['name'])} (comparison {tex(c[8:])}) gives peak $\\mu={v['joint_peak_dm']:.2f}$, native expected membership {v['gr_members']:.1f}, and log evidence ratio {v['gr_log_evidence']:.1f}."
            )
        if all(
            c in ctrl for c in ("control-28", "control-50", "control-119", "control-24")
        ):
            lines.append(
                "Both of the rejected galaxy-environment examples yield higher spatial--CMD evidence than either designated weak positive control. A local likelihood ratio alone would therefore misorder these real comparison objects. The membership and distance results remain conditional where an extended halo or deblending structure can mimic stellar counts."
            )
    ctrl_file = evid / "external_controls.json"
    if ctrl_file.exists():
        records = json.loads(ctrl_file.read_bytes())
        usable = []
        for cid, arms in records.items():
            for arm, result in arms.items():
                if result.get("status") == "measured" and result["control_n"] > 0:
                    name = ctrl[cid]["name"]
                    usable.append(
                        f"{tex(name)} in {arm.upper()} ({result['control_k']}/{result['control_n']})"
                    )
        if usable:
            lines.append(
                "At the preselected validation positions the same external distance optimization gives "
                + ", ".join(usable)
                + " comparison apertures reaching the target statistic. The remaining control fields provide too little matched external coverage to estimate contamination among selected DR11 peaks. We retain the footprint and sample-size failures in the archive."
            )
    keys = ["DR11-C049", "DR11-C014", "DR11-C040", "DR11-C104"]
    fig, axs = plt.subplots(2, 2, figsize=(7.5, 4.4), layout="constrained")
    for ax, cid in zip(axs.flat, keys):
        ax.set(
            title=cid,
            xlabel="DR11 photometric membership",
            ylabel="Updated membership",
            xlim=(-0.05, 1.05),
            ylim=(-0.05, 1.05),
        )
        ax.plot([0, 1], [0, 1], color=".7", ls="--", lw=0.8)
        if cid not in items:
            continue
        e = items[cid]["evidence"]
        for a in e.get("gaia_sources", []):
            if a["parallax_err"] and a["parallax"] is not None:
                ax.scatter(
                    a["p_initial"],
                    a["p_final"],
                    c=a["parallax"] / a["parallax_err"],
                    cmap="coolwarm",
                    vmin=-4,
                    vmax=4,
                    s=22,
                    edgecolor=".2",
                    lw=0.3,
                )
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize

    fig.colorbar(
        ScalarMappable(norm=Normalize(-4, 4), cmap="coolwarm"),
        ax=axs.ravel().tolist(),
        label="Measured parallax / formal error",
    )
    fig.savefig(src / "figures" / "membership.pdf")
    plt.close(fig)
    lines.append(
        graphic(
            "membership",
            "Each point is a Gaia match to a native source in the dominant distance mode. The diagonal marks unchanged membership. The parallax color scale saturates at four formal standard errors. Both photometric color and astrometric evidence can move a point away from the diagonal.",
        )
    )
    native = [
        (k, b, h)
        for k, v in items.items()
        for b, h in v["evidence"]["native"].items()
        if h.get("status") == "measured"
    ]
    if native:
        both = [c for c in items if sum(k == c for k, b, h in native) == 2]
        ng = [h for c, b, h in native if b == "g"]
        nr = [h for c, b, h in native if b == "r"]
        lines.append(
            f"Native cutout calibration succeeded in {len(ng)} $g$ and {len(nr)} $r$ images, including {len(both)} two-band positions. The independent extraction uses empirical PSF widths from field stars, a correlated-noise correction, and separate stellar calibration in each band. Point sources were injected at usable blank positions before re-extraction. "
        )
        for b, dat in (("g", ng), ("r", nr)):
            if dat:
                rec = np.sum([d["injections"] for d in dat], axis=0)
                lines.append(
                    f"In ${b}$ the median local five-sigma depth is {np.median([d['depth5_dereddened'] for d in dat]):.2f} mag and median seeing {np.median([d['seeing_arcsec'] for d in dat]):.2f} arcsec. At injected signal-to-noise six, {int(rec[1,1])}/{int(rec[1,2])} point sources are recovered. The sign-reversed images produced {sum(d['negative_peaks'] for d in dat)} peaks in this band. These experiments assess isolated sources on the native coadds; close unresolved pairs and the brightest stellar wings can have lower recovery."
                )
    return lines


def selection(src, evid, items, inj):
    from scripts.v19_paper import plot_fig

    f = evid / "injection_population.json"
    if not f.exists():
        return []
    trials = json.loads(f.read_bytes())
    assert len(trials) == 144
    spatial = [a for a in trials if a["spatial"] == "True"]
    lost = [a for a in spatial if a["available_postselection"] != "True"]
    passed = [a for a in spatial if a["available_postselection"] == "True"]
    assert (len(spatial), len(lost), len(passed)) == (39, 11, 28)

    def med(a, k):
        return np.median([float(t[k]) for t in a])

    txt = f"The eleven losses have median {med(lost,'N_used'):.0f} selected image sources and realized $M_V={med(lost,'realized_MV_proxy'):.2f}$. The 28 survivors have corresponding medians of {med(passed,'N_used'):.0f} and {med(passed,'realized_MV_proxy'):.2f}. Changes of stellar content across the radius cells prevent interpreting their differences as pure size effects."
    fig, (a, b) = plt.subplots(1, 2, figsize=(8, 3.25))
    groups = ("all_formal", "rh_3_15", "rh_15_30", "rh_3_30")
    import csv

    rec = {
        r["stratum"]: r
        for r in csv.DictReader(
            open(
                "results/v14/post_review_analysis_20261210/known_recovery_intervals.csv"
            )
        )
    }
    for j, (key, col) in enumerate((("spatial", "#25716d"), ("joint", "#96435c"))):
        xs = []
        ys = []
        err = []
        for i, k in enumerate(groups):
            r = rec[k]
            v = int(r[key]) / int(r["N"])
            xs.append(i + 0.16 * j)
            ys.append(v)
            err.append([v - float(r[key + "_lo"]), float(r[key + "_hi"]) - v])
        a.errorbar(
            xs, ys, yerr=np.array(err).T, fmt="o", color=col, capsize=3, label=key
        )
    a.set_xticks(range(4), ["All", "3–15", "15–30", "3–30"])
    a.set(xlabel="Benchmark radius bin (pc)", ylabel="Recovered fraction", ylim=(0, 1))
    a.legend()
    for i, site in enumerate(sorted({r["site"] for r in trials})):
        sub = [r for r in trials if r["site"] == site]
        rr = np.array(sorted({float(t["rh_pc"]) for t in sub}))
        for st, ls in (("spatial", "--"), ("available_postselection", "-")):
            y = [
                np.mean([t[st] == "True" for t in sub if float(t["rh_pc"]) == v])
                for v in rr
            ]
            b.plot(
                rr,
                y,
                ls,
                marker="o",
                ms=3,
                color=["#456e93", "#b55c45", "#447c65"][i],
                label=f"Sky {i+1}" if st == "spatial" else "",
            )
    b.set(
        xlabel="Injected half-light radius (pc)",
        ylabel="Recovered fraction",
        ylim=(-0.025, 1),
    )
    b.legend(fontsize=7)
    return [
        txt,
        plot_fig(
            fig,
            src,
            "selection",
            "Left: spatial (green) and joint position--distance (burgundy) recovery in the literature benchmark, with exact marginal binomial intervals. Right: spatial (dashed) and postselection (solid) fractions for three measured CCD backgrounds. Only the registered 100 kpc node is shown.",
        ),
    ]


def appendix_entries(items):
    from scripts.v19_paper import tex, num

    text = [r"\section{Individual observing tests}"]
    for cid, value in items.items():
        row, e = value["row"], value["evidence"]
        m = e["modes"][0]
        f = m["forecast"]
        parts = [
            r"\noindent\hypertarget{"
            + cid
            + r"}{\textbf{"
            + cid
            + r"}}. "
            + tex(row["conclusion"])
            + ".",
            f"The favored mode gives {m['members'][1]:.0f} members in the fitted aperture (68 percent interval {m['members'][0]:.0f}--{m['members'][2]:.0f}).",
        ]
        vals = [
            f"{arm.upper()} {q['control_k']}/{q['control_n']}"
            for arm, q in e["phot"].items()
            if q.get("status") == "measured"
        ]
        if vals:
            parts.append(
                "Field apertures reaching the central CMD score: "
                + ", ".join(vals)
                + "."
            )
        else:
            parts.append(
                "Independent two-band foreground calibration is insufficient at this position."
            )
        if e["foreground"] or e["spec"]:
            parts.append(
                f"Gaia downweights {len(e['foreground'])} photometric stars; DESI covers {len(e['spec'])} distinct contributors."
            )
        other = [v for v in e["modes"][1:] if v["mass"] >= 0.05]
        if other:
            parts.append(
                "Secondary modes "
                + ", ".join(f"{v['peak_dm']:.2f} mag ({v['mass']:.2f})" for v in other)
                + "."
            )
        parts.append(
            f"At the requested depths $g={f[1][0]:.1f}$ and $r={f[1][1]:.1f}$, the predicted resolved count is {f[1][2]:.0f} ({f[0][2]:.0f}--{f[2][2]:.0f}) at seeing {row['target_seeing_arcsec']:.2f} arcsec. The current bright-member expectation is {m['bright'][1]:.0f} for $r_0<20.5$."
        )
        for v in other[:1]:
            if "forecast" in v:
                parts.append(
                    f"The competing distance instead requires $g={v['forecast'][1][0]:.1f}$ and $r={v['forecast'][1][1]:.1f}$."
                )
        bright = e.get("bright_spectroscopy", [])
        if bright:
            s = bright[0]
            parts.append(
                f"The best isolated bright prospect lies at ({s['ra']:.5f}, {s['dec']:.5f}) deg, with $r_0={s['r0']:.2f}$ and membership {s['p']:.2f}."
            )
        text.append(" ".join(parts) + "\n")
    return text
