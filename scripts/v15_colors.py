"""Summarize supplementary native passbands and finite parameter resolution."""

from pathlib import Path
import numpy as np
import fitsio
from scipy.signal import find_peaks
from scipy.special import logsumexp
from scripts.v15_candidate import OUT, read, bindings
from scripts.v14_post_images import bricknames, ROOT
from scripts.v14_post_review import DATA
from ls_satsearch.run import write_csv, read_csv, write_json


def measure(row):
    n = row["number"]
    scan = read(row["scan"])
    cfg = scan["config"]
    reg = cfg.get("region", "south")
    dm = read(OUT / "cards" / (n + ".json"))["best"][0]["dm"]
    model = DATA / "resources" / cfg["isochrone"]
    hdr = next(l[1:].split() for l in open(model) if l.startswith("#") and "int_IMF" in l and "M_ini" in l)
    cols = np.loadtxt(model)
    w = np.maximum(0, np.gradient(cols[:, hdr.index("int_IMF")]))
    prev = read(OUT / "images" / (n + ".json"))
    ids = np.array([s["id"] for s in prev["sources"]])
    out = []
    for bid in np.unique(ids[:, 1]):
        key = bricknames(reg)[bid]
        file = ROOT / reg / "tractor" / key[:3] / ("tractor-" + key + ".fits")
        with fitsio.FITS(file) as F:
            h = F[1]
            names = {k.lower() for k in h.get_colnames()}
            idx = {int(x): j for j, x in enumerate(h.read_column("OBJID"))}
            fields = ["objid", "release", "brickid"] + [
                k + "_" + b
                for b in "griz"
                for k in ("flux", "flux_ivar", "nobs", "mw_transmission")
                if k + "_" + b in names
            ]
            group = ids[ids[:, 1] == bid]
            stars = h.read(rows=sorted(idx[i] for i in group[:, 2] if i in idx), columns=fields, lower=True)
        for star in stars:
            idtuple = tuple(int(star[k]) for k in ("release", "brickid", "objid"))
            if not np.any((group == idtuple).all(1)):
                continue
            pred = cols[:, [hdr.index("g"), hdr.index("r")]] + dm
            mag = []
            sig = []
            for b in "gr":
                flux, iv, T = [star[k + "_" + b] for k in ["flux", "flux_ivar", "mw_transmission"]]
                mag.append(22.5 - 2.5 * np.log10(flux / T))
                sig.append(np.hypot(0.045, 1.08574 / (flux * np.sqrt(iv))))
            logp = np.log(np.maximum(w, 1e-300)) - 0.5 * np.sum(((pred - mag) / sig) ** 2, axis=1)
            weights = np.exp(logp - logsumexp(logp))
            for b in "iz":
                result = dict(number=n, band=b, id=list(idtuple), state="missing_native_weight")
                if set(k + "_" + b for k in ["flux", "flux_ivar", "nobs", "mw_transmission"]) <= names:
                    flux, iv, no, T = [
                        star[k + "_" + b] for k in ["flux", "flux_ivar", "nobs", "mw_transmission"]
                    ]
                    if iv > 0 and no > 0 and T > 0 and np.isfinite(flux + iv + T):
                        result["state"] = "no_validated_native_template"
                        # North transformed model only calibrated in gr.
                        if reg == "south" and b in hdr:
                            ff = 10 ** (0.4 * (22.5 - dm - cols[:, hdr.index(b)])) * T
                            ex = np.dot(weights, ff)
                            result.update(
                                state="measured",
                                pull=(flux - ex)
                                / np.sqrt(1 / iv + np.dot(weights, (ff - ex) ** 2) + (0.05 * ex) ** 2),
                            )
                out.append(result)
    write_csv(OUT / "colors" / (n + ".csv"), out)
    grid = read_csv(OUT / "grids" / (n + ".csv"))
    modes = []
    for h in range(2):
        g = [v for v in grid if int(v["bg"]) == h]
        dm = np.array([float(v["dm"]) for v in g])
        lr = np.log([float(v["rh"]) for v in g])
        ts = np.array([float(v["ts"]) for v in g])
        near = ts >= ts.max() - 2.3
        cnt = np.unique(dm)
        yy = np.array([ts[dm == v].max() for v in cnt])
        peak = find_peaks(np.r_[-np.inf, yy, -np.inf])[0] - 1
        w = np.exp((ts - ts.max()) / 2)
        w /= w.sum()
        cov = np.cov(dm, lr, aweights=w, ddof=0)
        modes.append(
            dict(
                bg=h,
                delta23_DM_nodes=cnt[np.isin(cnt, dm[near])].tolist(),
                DM_profile=yy.tolist(),
                DM_nodes=cnt.tolist(),
                local_maxima_dm=cnt[peak].tolist(),
                deltaTS_local_maxima=(yy.max() - yy[peak]).tolist(),
                dm_logrh_grid_corr=float(cov[0, 1] / np.sqrt(cov[0, 0] * cov[1, 1])),
            )
        )
    return dict(
        number=n,
        profile=modes,
        **{
            b: dict(
                measured=sum(v["band"] == b and v["state"] == "measured" for v in out),
                over3=sum(v["band"] == b and abs(v.get("pull", 0)) > 3 for v in out),
                missing_data=sum(v["band"] == b and v["state"] == "missing_native_weight" for v in out),
                missing_template=sum(
                    v["band"] == b and v["state"] == "no_validated_native_template" for v in out
                ),
            )
            for b in "iz"
        },
    )


def append_cards(priv, measurements):
    path = priv / "cards.md"
    text = path.read_text().split("\n## 附表")[0]
    lines = [
        "",
        "## 附表　额外通带与距离解",
        "",
        "列出主要贡献源中有预测且可实测的源数；括号内为绝对残差超过三倍模型与观测联合误差的数量。距模相关系数按局部离散似然权重估计。",
        "",
        "| 编号 | i 测量（偏离） | z 测量（偏离） | 距模与 log 半径相关系数（两种背景） | 距主解 ΔTS 不超过 4 的距模峰（两种背景） |",
        "|---|---:|---:|---|---|",
    ]
    for v in measurements:
        modes = [
            list(np.array(p["local_maxima_dm"])[np.array(p["deltaTS_local_maxima"]) <= 4])
            for p in v["profile"]
        ]
        modes = [[float(x) for x in series] for series in modes]
        corr = [round(p["dm_logrh_grid_corr"], 2) for p in v["profile"]]
        lines.append(
            f"| {v['number']} | {v['i']['measured']}（{v['i']['over3']}） | {v['z']['measured']}（{v['z']['over3']}） | {corr} | {modes} |"
        )
    path.write_text(text.rstrip() + "\n" + "\n".join(lines) + "\n")


if __name__ == "__main__":
    (OUT / "colors").mkdir(exist_ok=True)
    b = bindings()
    targets = read(OUT / "shortlist_ids.json")["chosen"]
    vals = [measure(b[n]) for n in targets]
    write_json(OUT / "delivery/private/additional_passbands.json", vals)
    append_cards(OUT / "delivery/private", vals)
    write_json(
        OUT / "delivery/aggregate/passbands.json",
        {band: {k: sum(v[band][k] for v in vals) for k in vals[0][band]} for band in "iz"},
    )
