"""Plot native independent detections and controls at the same fixed locations."""

from pathlib import Path
from matplotlib import pyplot as plt
import numpy as np
from scripts.v18_objects import read


def make(out, dest):
    material = []
    for file in (out / "photometry").glob("*.npz"):
        arm = file.stem.split("-")[-1]
        cid = file.stem[:9]
        obj = out / "objects" / (cid + ".json")
        if not obj.exists() or arm == "delve":
            continue
        e = read(obj)["evidence"]
        record = e["phot"].get(arm, {})
        if record.get("status") == "measured":
            material.append((cid, arm, file, record, e["modes"][0]["peak_dm"]))
    order = sorted(material, key=lambda t: (t[3]["control_tail"], -t[3]["control_n"]))
    cases = []
    for cid, arm in (
        ("DR11-C096", "ps1"),
        ("DR11-C104", "ps1"),
        (None, "cadc"),
        (None, None),
    ):
        case = next(
            (
                q
                for q in order
                if (cid is None or q[0] == cid)
                and (arm is None or q[1] == arm)
                and all(q[0] != p[0] for p in cases)
            ),
            None,
        )
        if case:
            cases.append(case)
    if cases:
        panel(cases, dest / "external_cmd.pdf")
    strongest = []
    for q in order:
        cid, arm, file, rec, dm = q
        if (
            rec["control_n"] >= 8
            and rec["control_tail"] < 0.05
            and abs(rec["best_dm"] - dm) <= 0.75
            and not any(s[0] == cid for s in strongest)
        ):
            if not read(out / "objects" / (cid + ".json"))["row"]["identity"]:
                strongest.append(q)
        if len(strongest) == 3:
            break
    if strongest:
        panel(strongest, dest / "supporting_sequences.pdf")


def panel(cases, filename):
    fig, axes = plt.subplots(
        len(cases),
        3,
        figsize=(8.1, 2.18 * len(cases)),
        layout="constrained",
        squeeze=False,
    )
    for (cid, arm, file, rec, dm), (a, b, c) in zip(cases, axes):
        with np.load(file) as f:
            gr = f["gr"]
            on = f["on"]
            off = f["off"]
            loc = f["iso"]
            axis = f["axis"]
            x, y = f["xy"]
            mask = f["mask"]
        for k, color, label in ((off, ".70", "Comparison"), (on, "#713656", "Core")):
            a.scatter(
                gr[k, 0] - gr[k, 1],
                gr[k, 0],
                s=8 if label == "Core" else 4,
                color=color,
                alpha=0.8,
                label=label,
            )
        for idx in np.split(
            np.arange(len(loc)), np.flatnonzero(np.abs(np.diff(loc[:, 0])) > 1.2) + 1
        ):
            a.plot(loc[idx, 0] - loc[idx, 1], loc[idx, 0] + dm, lw=0.6, color="#24776e")
        a.set(
            xlabel="Dereddened g − r",
            ylabel="Dereddened g",
            xlim=(-0.5, 1.15),
            ylim=(max(23.0, gr[:, 0].max() + 0.1), 16),
            title=cid + " · " + arm.upper(),
        )
        a.legend(fontsize=6)
        b.imshow(
            mask,
            extent=[axis[0], axis[-1], axis[0], axis[-1]],
            origin="lower",
            cmap="Greys_r",
            vmin=0,
            vmax=1,
        )
        b.scatter(x[off], y[off], s=3, c=".7")
        b.scatter(x[on], y[on], s=5, c="#713656")
        lim = min(9, max(2, 4 * rec["core_arcmin"]))
        b.set(
            xlim=(-lim, lim),
            ylim=(-lim, lim),
            xlabel="East (arcmin)",
            ylabel="North (arcmin)",
            title="Joint footprint",
        )
        c.plot(rec["dms"], rec["central_score"], color="#713656")
        c.axvline(dm, lw=1, ls="--", c="#24776e")
        c.set(
            xlabel="Distance modulus",
            ylabel="−log₁₀ binomial tail",
            title=f"Controls ≥ peak: {rec['control_k']}/{rec['control_n']}",
        )
    fig.savefig(filename)
    plt.close(fig)
