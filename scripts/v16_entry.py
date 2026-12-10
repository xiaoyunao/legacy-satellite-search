"""Close the registered seed inventory on its original scan, cut and cached field."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from ls_satsearch.review import fit_at_peak
from ls_satsearch.search import CMD, exact_onoff, point_fit
from ls_satsearch.run import read_csv, write_csv, write_json, sha
from scripts.v14_post_photometry import local_data
from scripts.v14_post_review import QUAL, compact, DATA
from scripts.v15_candidate import OUT as V1, read

OUT = V1.parent / "one_result_20261210"


def inventory():
    cuts = {r["detection_id"]: float(r["cutoff"]) for r in read_csv(QUAL)}
    scans = {
        (src, r["field"]): r
        for r in read_csv(V1 / "baseline/scan_versions.csv")
        for src in r["sources"].split("|")
    }
    rows = []
    for idx, r in enumerate(read_csv(V1 / "seed_status.private.csv")):
        if r["current"] != "not_attempted":
            continue
        sc = scans[r["input"], r["field"]]
        dm, rh = float(r["dm"]), float(r["rh_arcmin"])
        nodes = sum(
            bool(compact(dict(dm=dm + d, rh_arcmin=rh * m)))
            for d in (-0.25, 0, 0.25)
            for m in (0.7, 1.0, 1.4)
        )
        cut = cuts[r["detection"]]
        passing = float(r["score"]) >= cut
        state = (
            "pending" if nodes and passing else ("seed_below_cut" if not passing else "grid_outside_domain")
        )
        rows.append(
            dict(
                **r,
                key=f"E{idx:05d}",
                scan=sc["manifest"],
                scan_hash=sc["sha"],
                scan_version=sc["version"],
                cutoff=cut,
                nodes=nodes,
                seed_above_cut=passing,
                state=state,
            )
        )
    assert len(rows) == 2514
    write_csv(OUT / "inventory.csv", rows)
    return rows


def field_job(rows):
    first = rows[0]
    assert sha(Path(first["scan"])) == first["scan_hash"]
    center = dict(fit_ra_deg=first["seed_ra_deg"], fit_dec_deg=first["seed_dec_deg"])
    f, area, raw, s, _, _, model, cfg, ids = local_data(dict(scan=first["scan"], mode=center), float("inf"))
    cmd = CMD(s, model, cfg)
    weights = lru_cache(maxsize=6)(cmd.weights)
    tree = cKDTree(s[:, :2])
    for r in rows:
        path = OUT / "fits" / (r["key"] + ".json")
        if path.exists():
            continue
        x, y = f.xy(float(r["seed_ra_deg"]), float(r["seed_dec_deg"]))
        peak = dict(x=x, y=y, dm=float(r["dm"]), rh_arcmin=float(r["rh_arcmin"]))
        fit = fit_at_peak(peak, s, f, area, cmd, weights=weights)
        res = dict(key=r["key"], scan_hash=r["scan_hash"], numeric="insufficient_background")
        if fit is not None:
            opt, stat, idx, p, ratio = fit
            keep = np.ones(len(s), bool)
            keep[idx[np.argsort(p)[::-1][:3]]] = False
            reduced, _, _ = point_fit(s[keep], cmd, f, area, opt, ratio=ratio[keep])
            drop = float(reduced["ts"]) if reduced else 0.0
            mask = weights(peak["dm"])[0] & (s[:, 4:6] <= 2.5 / np.log(10) / 7).all(1)
            on, off, *_ = exact_onoff(f, x, y, peak["rh_arcmin"], tree, area, mask)
            neff = p.sum() ** 2 / (p @ p) if p.sum() else 0.0
            fail = [
                name
                for name, good in (
                    ("C_size_or_DM", compact(opt)),
                    ("low_CMD_count", on >= 5),
                    ("top3_instability", drop >= 4),
                    ("low_effective_members", neff >= 4),
                    ("center_shift", np.hypot(opt["x"] - x, opt["y"] - y) <= max(2.0, peak["rh_arcmin"])),
                )
                if not good
            ]
            mem = OUT / "fit_members" / (r["key"] + ".npz")
            numeric = np.column_stack([ids[idx][k] for k in ("RELEASE", "BRICKID", "OBJID")])
            np.savez_compressed(mem, source_ids=numeric, probability=p)
            res.update(
                numeric="failed_tests" if fail else "passes_pending_image",
                failures=fail,
                mode=dict(
                    fit_ra_deg=float(opt["ra_deg"]),
                    fit_dec_deg=float(opt["dec_deg"]),
                    fit_dm=opt["dm"],
                    fit_rh_arcmin=opt["rh_arcmin"],
                    C_refit_TS_without_top3=drop,
                    effective_members=float(neff),
                    cmd_on_snr7=int(on),
                    cmd_off_snr7=int(off),
                    **stat,
                ),
                member=str(mem),
                member_hash=sha(mem),
            )
        write_json(path, res)
    return len(rows)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--pilot", action="store_true")
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    for folder in ("fits", "fit_members"):
        (OUT / folder).mkdir(parents=True, exist_ok=True)
    rows = inventory()
    groups = defaultdict(list)
    for r in rows:
        if r["state"] == "pending" and not (OUT / "fits" / (r["key"] + ".json")).exists():
            groups[r["scan"]].append(r)
    jobs = list(groups.values())
    print(dict(Counter(r["state"] for r in rows)), "remaining fields", len(jobs), flush=True)
    if args.pilot:
        jobs = jobs[:3]
    with ProcessPoolExecutor(args.workers) as pool:
        print("executed", sum(pool.map(field_job, jobs)), flush=True)


if __name__ == "__main__":
    main()
