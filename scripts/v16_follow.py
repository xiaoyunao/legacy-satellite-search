"""Trace image-vetted branches to physical objects and apply the same retained-sample tests."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from scripts import v15_local, v15_profiles, v15_colors
from scripts.v15_candidate import read, OUT as V1, OLD, bindings
from scripts.v16_modes import equivalent
from scripts.v16_evidence import evidence
from scripts.v16_entry import OUT
from ls_satsearch.run import read_csv, write_json, sha
from ls_satsearch.search import CMD, load_isochrone, point_fit
from scripts.v14_post_photometry import local_data
from scripts.v14_post_review import DATA


def host_distances():
    row = bindings()["65"]
    m = row["mode"]
    rh = float(m["fit_rh_arcmin"])
    side = max(75.0, min(120.0, 64 * rh))
    f, area, _, s, _, _, model, cfg, _ = local_data(row, side)
    cmd = CMD(s, model, cfg)
    target = f.xy(float(m["fit_ra_deg"]), float(m["fit_dec_deg"]))
    host_dm = next(
        float(r["known_dm"])
        for r in read_csv(V1 / "delivery/private/science_master.csv")
        if r["number"] == "65"
    )
    q = read(V1 / "pilot/65.json")["host_matched"]
    dms = [float(m["fit_dm"]), host_dm]
    ratios = [cmd.weights(dm)[1] for dm in dms]
    results = []
    for x, y in [target, *q["control_xy"]]:
        scores = []
        for dm, ratio in zip(dms, ratios):
            fit, _, _ = point_fit(s, cmd, f, area, dict(x=x, y=y, dm=dm, rh_arcmin=rh), ratio=ratio)
            scores.append(fit["ts"] if fit else None)
        results.append(scores)
    write_json(
        OUT / "host_fixed_sample.json",
        dict(
            dm=dms,
            ts_by_position=results,
            delta_candidate_minus_host=[a - b if None not in (a, b) else None for a, b in results],
            definition="Same gr stars, radius and position. Target first, then original matched host-ellipse comparison positions. Conditional two-template comparison.",
        ),
    )


def limited_predictions():
    host_distances()
    master = read_csv(V1 / "delivery/private/science_master.csv")
    rows = bindings()
    for r in master:
        n = r["number"]
        path = OUT / "predictions" / (n + ".json")
        if r["assessment"] != "1" or (OUT / "evidence" / (n + ".json")).exists() or path.exists():
            continue
        loc = read(V1 / "local" / (n + ".json"))
        scan = read(rows[n]["scan"])
        cfg = scan["config"]
        model = DATA / "resources" / cfg["isochrone"]
        assert sha(model) == scan["model_sha256"]
        hdr = next(l[1:].split() for l in open(model) if "M_ini" in l and "int_IMF" in l)
        stages = np.loadtxt(model, usecols=[hdr.index("stage" if "stage" in hdr else "label")])
        mags, imf, _ = load_isochrone(model)
        ms = np.flatnonzero((stages < 2) & (stages >= 0))
        turn = ms[np.argmin((mags[:, 0] - mags[:, 1])[ms])]
        dm = float(r["dm"])
        target = np.maximum(mags[turn] + dm + 1, np.array([cfg["g_max"], cfg["r_max"]]) + 1)
        caps = np.minimum(loc["g_r_5sigma"], [cfg["g_max"], cfg["r_max"]])
        counts = float(rows[n]["mode"]["richness"]) * float(rows[n]["mode"]["profile_integral"])
        gain = imf[(mags + dm <= target).all(1)].sum() / imf[(mags + dm <= caps).all(1)].sum()
        write_json(
            path,
            dict(
                turnoff_gr=(mags[turn] + dm).tolist(),
                target_limits_gr=target.tolist(),
                target_seeing_arcsec=min(1.0, 0.7 * min(loc["seeing"])),
                expected_selected_now=counts,
                expected_resolved_to_target=float(counts * gain),
                model="conditional on the original C distance and richness; ideal separable stars at fixed footprint",
            ),
        )


def characterize(r):
    n = r["number"]
    sub = OUT / "branches"
    v15_local.OUT = sub
    v15_local.OLD = sub
    if (OUT / "evidence" / (n + ".json")).exists():
        return
    if not (sub / "local" / (n + ".json")).exists():
        v15_local.measure(r)
    local = read(sub / "local" / (n + ".json"))
    outcome = read(sub / "outcomes" / (n + ".json"))
    q = outcome["sky"]
    if not (
        all(local["checks"].values())
        and q["N"] >= 16
        and q["k"] == 0
        and (local["dual_matched_TS"] or 0) >= 4
        and local["bright_cmd_excess"] > 0
        and local["dual_cmd_excess"] > 0
    ):
        return
    write_json(sub / "joint" / (n + ".json"), q)
    v15_profiles.OUT = sub
    v15_profiles.OLD = sub
    # The first three native stamps from triage and the full probability audit use different memberships.
    # Keep triage immutable and calculate the profile products in a distinct directory.
    prof = OUT / "branch-profiles"
    for f in ("local", "joint"):
        if not (prof / f).exists():
            (prof / f).symlink_to(sub / f)
    v15_profiles.OUT = prof
    v15_profiles.profiles(r)
    v15_colors.OUT = prof
    if not (prof / "colors" / (n + ".json")).exists():
        write_json(prof / "colors" / (n + ".json"), v15_colors.measure(r))
    evidence(r, branch=True)


def main(workers):
    sub = OUT / "branches"
    prof = OUT / "branch-profiles"
    for f in ("local", "joint"):
        (sub / f).mkdir(exist_ok=True)
    for root in (prof, OUT / "branch-extension"):
        for f in ("members", "images", "z", "colors", "cards", "grids"):
            (root / f).mkdir(parents=True, exist_ok=True)
        for f in ("local", "joint"):
            if not (root / f).exists():
                (root / f).symlink_to(sub / f)
        if not (root / "sdss.dat").exists():
            (root / "sdss.dat").symlink_to(V1 / "sdss.dat")
    (OUT / "predictions").mkdir(exist_ok=True)
    limited_predictions()
    original = bindings()
    main_nums = {r["number"] for r in read_csv(V1 / "delivery/private/science_master.csv")}
    anchors = [original[n] for n in sorted(main_nums)]
    branch_rows = read(OUT / "branch_bindings.json")
    from scripts.v16_support import resolve

    for row in branch_rows:
        resolve(row)
    keep = []
    check = []
    for r in branch_rows:
        path = sub / "outcomes" / (r["number"] + ".json")
        if not path.exists():
            continue
        o = read(path)
        if o["state"] not in ("matched_sky_supported", "control_or_background_limited"):
            continue
        same = next((x for x in anchors if equivalent(r, x)), None)
        if same is None:
            anchors.append(r)
        check.append(
            dict(number=r["number"], object=(same or r)["number"], same=bool(same), outcome=o["state"])
        )
        # All passing modes keep separate evidence, including changed evidence at a human negative.
        if o["state"] == "matched_sky_supported":
            keep.append(r)
    write_json(OUT / "physical_branches.json", check)
    print("physical associations", len(check), "eligible for joint checks", len(keep), flush=True)
    with ProcessPoolExecutor(workers) as pool:
        list(pool.map(characterize, keep))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--predictions-only", action="store_true")
    a = parser.parse_args()
    if a.predictions_only:
        (OUT / "predictions").mkdir(exist_ok=True)
        limited_predictions()
    else:
        main(a.workers)
