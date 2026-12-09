"""Paired, fixed host-environment replay using existing group scores and owned centre rasters."""

from pathlib import Path
import os
import fitsio
import numpy as np
from scipy.stats import chi2
from ls_satsearch.run import read_csv, write_csv, write_json, sha
from ls_satsearch.group_budget import groups, cut
from ls_satsearch.data import Field
from scripts.v14_closure_controls import peak_path
from scripts.v14_closure_compact_replay import recover
from scripts.v14_post_review import ROOT, DATA, read
from scripts.v15_candidate import OUT

PLAN = Path("configs/v14/host_stratified_v1.json")


def outside(ra, dec, hosts, lim):
    ok = np.ones(np.broadcast_shapes(np.shape(ra), np.shape(dec)), bool)
    dec = np.deg2rad(dec)
    for h in hosts:
        dec0 = np.deg2rad(h["dec"])
        dra = np.deg2rad(ra - h["ra"])
        east = np.cos(dec) * np.sin(dra)
        north = np.cos(dec0) * np.sin(dec) - np.sin(dec0) * np.cos(dec) * np.cos(dra)
        dot = np.sin(dec0) * np.sin(dec) + np.cos(dec0) * np.cos(dec) * np.cos(dra)
        ang = np.arctan2(east, north) - np.deg2rad(h["pa"])
        sep = np.rad2deg(np.arctan2(np.hypot(east, north), dot)) * 60
        ok &= sep * np.hypot(np.cos(ang), np.sin(ang) / h["ba"]) > lim * h["diam"] / 2
    return ok


def load(phase, name, hosts, lim):
    mp = Path(f"regional_v14_{phase}/results/summary/{name}-base/manifest.json")
    s = read(mp)
    spec = s["field"]
    f = Field(
        spec["ra"],
        spec["dec"],
        spec["width"],
        min(s["config"]["radii_arcmin"]) / 3,
        buffer=spec.get("buffer_arcmin", 102),
    )
    mask = np.load(DATA / s["owned_coverage_path"], mmap_mode="r")
    pix = 2 * f.limit / len(mask)
    axis = (np.arange(len(mask)) + 0.5) * pix - f.limit
    ii = np.flatnonzero(abs(axis) < f.width * 30)
    total = outer = 0
    for iy in np.array_split(ii, 32):
        y, x = np.nonzero(mask[np.ix_(iy, ii)])
        a, b = f.sky(axis[ii[x]], axis[iy[y]])
        total += len(a)
        outer += int(outside(a, b, hosts, lim).sum())
    area = total * (pix / 60) ** 2
    assert abs(area - s["area_deg2"]) < 1.0e-6
    pp = peak_path(s, mp, DATA)
    rows = []
    for row in read_csv(pp):
        if row["method"] == "A" and 16.5 <= float(row["dm"]) <= 20.75:
            m = {k: float(row[k]) for k in ("x", "y", "ra_deg", "dec_deg", "dm", "rh_arcmin", "score")}
            rows.append(dict(**m, ranking=m["score"], channel="A_base"))
    gs = groups(rows)
    clean = outside(
        np.array([a["ra_deg"] for a, _ in gs]), np.array([a["dec_deg"] for a, _ in gs]), hosts, lim
    )
    return {
        "original": (area, gs),
        "outside_host": (outer * (pix / 60) ** 2, [g for g, ok in zip(gs, clean) if ok]),
    }


def run():
    p = read(PLAN)
    h = fitsio.read(
        Path(os.environ["LS_DR11_ROOT"]) / "masking/SGA2025-ellipse-v1.6-dr11-south.kd.fits",
        ext=1,
        columns=["ra", "dec", "diam", "ba", "pa", "ref_id"],
        lower=True,
    )
    h = h[np.isin(h["ref_id"], p["host_ref_ids"])]
    assert len(h) == 2
    truth = {r["name"]: r for r in read_csv(ROOT / "census_comparison/known_recovery_summary.csv")}
    dest = OUT / "experiment"
    dest.mkdir(exist_ok=True)
    results = []
    for ph, part in p["phase"].items():
        thresh = {}
        for role in ("development", "evaluation_background", "targets"):
            ids = part[role]
            store = {k: [] for k in ("original", "outside_host")}
            for k in ids:
                bundle = load(ph, ids[k] if role == "targets" else k, h, p["ellipse_limit"])
                for arm, (a, gs) in bundle.items():
                    store[arm].append((a, [x["score"] for x, _ in gs]))
                    if role == "targets":
                        results.append(
                            dict(
                                phase=ph,
                                role=role,
                                arm=arm,
                                name=k,
                                area=a,
                                cutoff=thresh[arm],
                                **recover(gs, truth[k], thresh[arm]),
                            )
                        )
            for arm, items in store.items():
                a = sum(x[0] for x in items)
                scores = sum([x[1] for x in items], [])
                if role == "development":
                    thresh[arm] = cut(scores, a, p["budget"])[0]
                cutoff = thresh[arm]
                n = sum(s >= cutoff for s in scores) if cutoff is not None else None
                if role != "targets":
                    results.append(
                        dict(
                            phase=ph,
                            role=role,
                            arm=arm,
                            area=a,
                            cutoff=cutoff,
                            groups=n,
                            density=n / a if n is not None and a else None,
                            low=chi2.ppf(0.025, 2 * n) / (2 * a) if n else 0,
                            high=chi2.ppf(0.975, 2 * (n + 1)) / (2 * a) if n is not None and a else None,
                        )
                    )
            write_csv(dest / "replay.csv", results)
    write_json(
        dest / "receipt.json",
        dict(
            job=os.environ["SLURM_JOB_ID"],
            plan=sha(PLAN),
            output=sha(dest / "replay.csv"),
            host_shapes=[{k: float(row[k]) for k in h.dtype.names} for row in h],
        ),
    )


if __name__ == "__main__":
    run()
