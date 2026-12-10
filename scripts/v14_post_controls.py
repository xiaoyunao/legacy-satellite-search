"""Conditional LS likelihood responses at matched, disjoint real sky locations."""

from collections import Counter
from pathlib import Path
import os
import numpy as np
from scipy.spatial import cKDTree
from ls_satsearch.data import sample_pixels
from ls_satsearch.run import write_json, read_csv
from ls_satsearch.search import CMD, point_fit
from scripts.v14_post_photometry import local_data, median
from scripts.v14_post_review import OUT, read


def clean(p):
    return (p.get("sga_radius") in ("", None) or float(p["sga_radius"]) > 3) and float(
        p["separation"]
    ) > max(5, 2 * float(p["known_rh"] or 0))


def candidate(m):
    c = m["counts"]
    return (
        m["drop3"] >= 4
        and m["neff"] >= 4
        and m["coverage"] >= 0.75
        and (m["matched_ts"] or 0) >= 4
        and (m["bright_ts"] or 0) >= 4
        and c["cmd"]["on"] >= 5
        and min(c["cmd"]["excess"], c["cmd"]["matched_excess"], c["bright_cmd"]["matched_excess"]) > 0
        and c["ext_cmd"]["matched_excess"] < c["cmd"]["matched_excess"]
        and sum(
            p.get("FRACFLUX_R", 0) > 1 or p.get("FRACMASKED_R", 0) > 0.5 or p.get("FITBITS", 0) % 2 == 1
            for p in m["top"]
        )
        <= 1
    )


def priority(m):
    return min(m["drop3"], m["matched_ts"] or 0, m["bright_ts"] or 0)


def matches(row, dual=False, host=False, max_regions=32, *, source=local_data):
    mu, r = [float(row["mode"][k]) for k in ("fit_dm", "fit_rh_arcmin")]
    side = max(75.0, min(120.0, 64 * r))
    f, area, raw, s, valid, mags, model, cfg, ids = source(row, side)
    x, y = f.xy(float(row["mode"]["fit_ra_deg"]), float(row["mode"]["fit_dec_deg"]))
    peak = np.array([x, y])
    spatial = cKDTree(s[:, :2])
    rx, ry = f.xy(raw["RA"], raw["DEC"])
    rt = cKDTree(np.column_stack([rx, ry]))
    pix = 2 * f.limit / len(area)
    minaxis = (np.arange(len(area)) + 0.5) * pix - f.limit

    def cond(pos):
        ix, iy = [np.flatnonzero(abs(minaxis - v) <= 8.5 * r) for v in pos]
        a = np.hypot(minaxis[ix][None, :] - pos[0], minaxis[iy][:, None] - pos[1])
        m = (a > 3.5 * r) & (a <= 8.5 * r)
        g = area[np.ix_(iy, ix)]
        ann = (m & g).sum() * pix**2
        if not ann or not (a <= 1.5 * r).any():
            return None
        rg = np.array(rt.query_ball_point(pos, 8.5 * r), int)
        rg = rg[(rx[rg] - pos[0]) ** 2 + (ry[rg] - pos[1]) ** 2 > (3.5 * r) ** 2]
        if len(rg) < 5:
            return None
        z = raw["PSFDEPTH_G"][rg]
        tr = raw["MW_TRANSMISSION_G"][rg]
        k = (z > 0) & (tr > 0)
        z = 22.5 - 2.5 * np.log10(5 / np.sqrt(z[k])) + 2.5 * np.log10(tr[k])
        n = len(spatial.query_ball_point(pos, 8.5 * r)) - len(spatial.query_ball_point(pos, 3.5 * r))
        v = [
            median(z),
            median(raw["PSFSIZE_G"][rg]),
            median(raw["EBV"][rg]) if "EBV" in raw.dtype.names else None,
            n / ann,
            ann / (np.pi * (8.5**2 - 3.5**2) * r * r),
            float(g[a <= 1.5 * r].mean()),
        ]
        if dual:
            z = raw["PSFDEPTH_R"][rg]
            tr = raw["MW_TRANSMISSION_R"][rg]
            ok = (z>0) & (tr>0)
            v.extend([median(22.5-2.5*np.log10(5/np.sqrt(z[ok]))+2.5*np.log10(tr[ok])),median(raw["PSFSIZE_R"][rg])])
        if host:
            # UMi LVDB/Munoz 2018: semi-major half-light 18.3 arcmin, PA east of north.
            hra,hdec=f.xy(227.242,67.2221)
            east,north=pos-np.array([hra,hdec])
            pa=np.deg2rad(50)
            v.append(np.hypot(east*np.sin(pa)+north*np.cos(pa),(east*np.cos(pa)-north*np.sin(pa))/.45)/18.3)
        return None if None in v else np.array(v)

    # Spacing exceeds two outer footprints of the largest radius and centre displacement.
    spacing = 18 * r + 2 * pix
    n = int((side - 9 * r) / spacing)
    grid = [
        peak + spacing * np.array([i, j]) for i in range(-n, n + 1) for j in range(-n, n + 1) if (i or j)
    ]
    base = cond(peak)
    rejected = Counter()
    usable = []
    for p in grid:
        if any(abs(p) + 9 * r >= f.limit):
            rejected["field_edge"] += 1
            continue
        v = cond(p)
        if v is None or base is None:
            rejected["missing_conditions"] += 1
            continue
        limits=[0.35,0.30,0.03,max(0.15,0.4*base[3]),0.15,0.15]
        labels=["g_depth","g_seeing","extinction","density","annulus","core_area"] if dual else ["depth","seeing","extinction","density","annulus","core_area"]
        if dual:
            limits.extend([.35,.30]);labels.extend(["r_depth","r_seeing"])
        if host:
            limits.append(.35);labels.append("host_elliptical_radius")
        di=abs(v-base)/np.array(limits)
        if di.max() > 1:
            rejected[
                labels[di.argmax()]
            ] += 1
            continue
        usable.append((float(np.linalg.norm(di)), p))
    usable.sort(key=lambda pair: pair[0])
    dms = [mu - 0.25, mu, mu + 0.25]
    cmd = CMD(s, model, cfg)
    weights = {d: cmd.weights(d)[1] for d in dms}

    def scan(p):
        local = np.array(spatial.query_ball_point(p, 8.95 * r), int)
        ss = s[local]
        rows = []
        for dx, dy in [(0, 0), (-0.35, 0), (0.35, 0), (0, -0.35), (0, 0.35)]:
            for d in dms:
                for h in [0.7 * r, r, 1.4 * r]:
                    kw = dict(x=p[0] + dx * r, y=p[1] + dy * r, dm=d, rh_arcmin=h)
                    fit, _, _ = point_fit(ss, None, f, area, kw, ratio=weights[d][local])
                    if fit:
                        rows.append(
                            dict(
                                dm=d, rh=h, dx=dx * r, dy=dy * r, ts=fit["ts"], richness=fit["richness"]
                            )
                        )
        return rows

    trial = scan(peak)
    score = max((v["ts"] for v in trial), default=None)
    scores = []
    locations = []
    for _, p in usable[:max_regions]:
        values = scan(p)
        if values:
            scores.append(max(v["ts"] for v in values))
            locations.append(p.tolist())
        else:
            rejected["empty_fit_grid"] += 1
    k = sum(v >= score for v in scores) if score is not None else None
    return dict(
        number=row["number"],
        grid=trial,
        score=score,
        control_scores=scores,
        control_xy=locations,
        N=len(scores),
        k=k,
        tail=(k + 1) / (1 + len(scores)) if k is not None and scores else None,
        matches=len(usable),
        rejected=dict(rejected),
        quality=base.tolist() if base is not None else None,
    )


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor

    bindings = read(OUT / "bindings.private.json")
    env = {r["key"]: r for r in read_csv(OUT / "environment.private.csv")}
    pool = []
    for row in bindings:
        if row["assessment"] != "1" or row["control"]:
            continue
        m = read(OUT / "measurements" / f"{row['number']}.json")
        if clean(env[row["number"]]) and candidate(m):
            pool.append((priority(m), row))
    top = [r for _, r in sorted(pool, key=lambda p: -p[0])[:10]]
    write_json(OUT / "deep_plan.private.json", [r["number"] for r in top])
    dest = OUT / "controls"
    dest.mkdir(exist_ok=True)
    with ProcessPoolExecutor(2) as workers:
        pending = [r for r in top if not (dest / (r["number"] + ".json")).exists()]
        for result in workers.map(matches, pending):
            write_json(dest / (result["number"] + ".json"), result)
            print(result["number"], result["N"], result["k"], flush=True)
