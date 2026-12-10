"""Cache-only spatial, population, morphology and background tests at frozen C modes."""

from concurrent.futures import ProcessPoolExecutor
import math
import os
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.spatial import cKDTree
from ls_satsearch.data import sample_pixels
from ls_satsearch.run import field_cache, write_json, sha
from ls_satsearch.search import CMD, point_fit, load_isochrone
from scripts.v14_post_review import OUT, DATA, read
from scripts.v14_review_science import saved_members

# The handoff identified these anonymous examples for diagnostic comparisons.
DIAGNOSTIC_NUMBERS = {
    "1",
    "9",
    "12",
    "20",
    "28",
    "50",
    "70",
    "110",
    "S01",
    "S09",
    "S13",
    "S28",
    "S35",
    "S40",
}
PILOT = {"S01", "S28", "9", "28"}


def median(x):
    x = x[np.isfinite(x)]
    return float(np.median(x)) if len(x) else None


def richness(q, integral):
    if not len(q) or integral <= 0 or q.sum() <= integral:
        return 0.0, 0.0
    n = brentq(lambda s: (q / (1 + s * q)).sum() - integral, 0, (len(q) + 1) / integral)
    return float(2 * (np.log1p(n * q).sum() - n * integral)), float(n)


def local_data(row, half):
    scan = read(row["scan"])
    cfg = dict(scan["config"])
    cfg.setdefault("region", "south")
    field, full, area, _ = field_cache(
        Path(os.environ["LS_DR11_ROOT"]), DATA, scan["field"], cfg, None, cache_only=True
    )
    template = DATA / "resources" / cfg["isochrone"]
    if sha(template) != scan["model_sha256"]:
        raise ValueError("Changed template")
    mode = row["mode"]
    x, y = field.xy(float(mode["fit_ra_deg"]), float(mode["fit_dec_deg"]))
    # Read the index columns once in bounded sequential chunks of the accepted cache.
    chunks = []
    for start in range(0, len(full), 131072):
        part = full[start : start + 131072]
        xx, yy = field.xy(part["RA"], part["DEC"])
        chunks.append(part[(abs(xx - x) < half) & (abs(yy - y) < half)])
    raw = np.concatenate(chunks)
    from ls_satsearch.data import select

    sample, _, valid, mags, ok = select(raw, field, area, cfg)
    return (
        field,
        area,
        raw,
        sample,
        valid,
        mags,
        load_isochrone(template),
        cfg,
        raw[["RELEASE", "BRICKID", "OBJID"]][ok],
    )


def measure(row, directory=None, *, source=local_data):
    num = row["number"]
    dest = (directory or OUT) / "measurements" / f"{num}.json"
    if dest.exists() and "local_baseline_ts" in read(dest):
        return num
    f, area, raw, sample, valid, mags, model, cfg, ids = source(
        row, max(18, 6.25 * float(row["mode"]["fit_rh_arcmin"])) + 0.5
    )
    mode = row["mode"]
    ra, dec, dm, rh = [float(mode[k]) for k in ("fit_ra_deg", "fit_dec_deg", "fit_dm", "fit_rh_arcmin")]
    x, y = f.xy(ra, dec)
    gx, gy = f.xy(raw["RA"], raw["DEC"])
    rr = np.hypot(gx - x, gy - y)
    typ = np.char.strip(raw["TYPE"].astype("U"))
    psf = typ == "PSF"
    sel = psf & valid
    idx, prob, proof = saved_members(Path(row["member"]), mode, ids)
    rawidx = np.flatnonzero(sel)[idx]
    core = rr <= 1.5 * rh
    off = (rr > 3.5 * rh) & (rr <= 6 * rh)
    local = core | off
    take = np.flatnonzero(valid & local)
    err = np.column_stack(
        [1.0857362 / (raw["FLUX_" + b][take] * np.sqrt(raw["FLUX_IVAR_" + b][take])) for b in "GR"]
    )
    locus = np.zeros(len(raw), bool)
    locus[take] = CMD.top_hat(mags[take], err, dm, model[2])
    pix = 2 * f.limit / len(area)
    axis = (np.arange(len(area)) + 0.5) * pix - f.limit
    ix = np.flatnonzero(abs(axis - x) <= 6 * rh)
    iy = np.flatnonzero(abs(axis - y) <= 6 * rh)
    xx = axis[ix][None, :] - x
    yy = axis[iy][:, None] - y
    rad = np.hypot(xx, yy)
    support = area[np.ix_(iy, ix)]

    def quadrant(dx, dy):
        return (dx >= 0).astype(int) + 2 * (dy >= 0)

    qarea = quadrant(xx, yy)
    qs = quadrant(gx - x, gy - y)
    onarea = ((rad <= 1.5 * rh) & support).sum() * pix**2
    offmask = (rad > 3.5 * rh) & (rad <= 6 * rh)
    offarea = (offmask & support).sum() * pix**2
    depth = np.full(len(raw), np.nan)
    good = (raw["PSFDEPTH_G"] > 0) & (raw["MW_TRANSMISSION_G"] > 0)
    depth[good] = (
        22.5
        - 2.5 * np.log10(5 / np.sqrt(raw["PSFDEPTH_G"][good]))
        + 2.5 * np.log10(raw["MW_TRANSMISSION_G"][good])
    )
    dc = median(depth[core])
    fc = onarea / (math.pi * (1.5 * rh) ** 2)
    sectors = []
    for j in range(4):
        geom = offmask & (qarea == j)
        a = (geom & support).sum() * pix**2
        sd = median(depth[off & (qs == j)])
        if a > 0 and dc is not None and sd is not None:
            cost = abs(dc - sd) / 0.35 + abs(fc - (geom & support).sum() / max(1, geom.sum())) / 0.25
            sectors.append((cost, j, a))
    picked = sorted(sectors)[:2]
    mask = off & np.isin(qs, [v[1] for v in picked])
    altarea = sum(v[2] for v in picked)
    cats = {
        "cmd": valid & psf & locus,
        "off_cmd": valid & psf & ~locus,
        "ext_cmd": valid & ~psf & locus,
        "ext": valid & ~psf,
        "stars": sel,
        "bright_cmd": valid
        & psf
        & locus
        & (mags[:, 0] <= cfg["g_max"] - 0.5)
        & (mags[:, 1] <= cfg["r_max"] - 0.5),
    }
    results = {}
    for key, ok in cats.items():
        n = int((core & ok).sum())
        k = int((off & ok).sum())
        h = int((mask & ok).sum())
        results[key] = dict(
            on=n,
            off=k,
            matched=h,
            excess=n - k * onarea / offarea if offarea else None,
            matched_excess=n - h * onarea / altarea if altarea else None,
        )
    alt_density = results["stars"]["matched"] / altarea if altarea else 0
    q = prob / np.maximum(1 - prob, 1e-15) / max(float(mode["richness"]), 1e-15)
    alt_ts, alt_n = (
        richness(q * float(mode["bg_per_arcmin2"]) / alt_density, float(mode["profile_integral"]))
        if alt_density > 0
        else (None, None)
    )
    # Compare both magnitude limits on the local context already loaded above.
    tile = cfg["background_tile_arcmin"]
    nearest = np.floor(sample[:, :2] / tile)
    lo = np.floor((np.array([x, y]) - 6 * rh) / tile) - 1
    hi = np.floor((np.array([x, y]) + 6 * rh) / tile) + 1
    crop = ((nearest >= lo) & (nearest <= hi)).all(axis=1)
    bright = sample[crop & (sample[:, 2] <= cfg["g_max"] - 0.5) & (sample[:, 3] <= cfg["r_max"] - 0.5)]
    bc = dict(cfg, g_max=cfg["g_max"] - 0.5, r_max=cfg["r_max"] - 0.5)
    peak = dict(x=x, y=y, dm=dm, rh_arcmin=rh)
    local_fit, _, _ = point_fit(sample, CMD(sample, model, cfg), f, area, peak)
    fit, _, _ = point_fit(bright, CMD(bright, model, bc), f, area, peak)
    top = rawidx[np.argsort(prob)[::-1][:3]]
    source_quality = []
    within = np.flatnonzero(rr < max(6 * rh, 3) + 0.25)
    tree = cKDTree(np.column_stack((gx[within], gy[within])))
    for ii in top:
        near = tree.query([gx[ii], gy[ii]], k=2)[0][1] * 60
        source_quality.append(
            dict(
                source=[int(raw[k][ii]) for k in ("RELEASE", "BRICKID", "OBJID")],
                p=float(prob[np.flatnonzero(rawidx == ii)[0]]),
                neighbor_arcsec=float(near),
                **{
                    k: float(raw[k][ii])
                    for k in (
                        "MASKBITS",
                        "FITBITS",
                        "FRACMASKED_G",
                        "FRACMASKED_R",
                        "FRACFLUX_G",
                        "FRACFLUX_R",
                        "FRACIN_G",
                        "FRACIN_R",
                        "RCHISQ_G",
                        "RCHISQ_R",
                    )
                    if k in raw.dtype.names
                },
            )
        )
    env = {}
    for k, values in [
        ("g_depth", depth),
        ("EBV", raw["EBV"] if "EBV" in raw.dtype.names else np.full(len(raw), np.nan)),
    ] + [(s, raw[s]) for s in ("NOBS_G", "NOBS_R", "PSFSIZE_G", "PSFSIZE_R")]:
        env[k] = [median(values[m]) for m in (core, off, mask)]
    ctx = read(row["context"]) if row["batch"] == "main" else mode
    images = {
        k: ctx.get(k)
        for k in (
            "image_centre_complete",
            "image_expected_member_stamps",
            "image_missed_member_stamps",
            "g_centre",
            "r_centre",
        )
    }
    out = dict(
        number=num,
        rh=rh,
        dm=dm,
        ra=ra,
        dec=dec,
        saved_ts=float(mode["ts"]),
        drop3=float(mode["C_refit_TS_without_top3"]),
        neff=float(mode["effective_members"]),
        sum_p=float(prob.sum()),
        top3_share=float(prob[np.argsort(prob)[-3:]].sum() / max(prob.sum(), 1e-15)),
        area_on=float(onarea),
        area_off=float(offarea),
        coverage=float(fc),
        sector_area=float(altarea),
        sectors=[j for _, j, _ in picked],
        matched_ts=alt_ts,
        matched_richness=alt_n,
        local_baseline_ts=local_fit["ts"] if local_fit else None,
        bright_ts=fit["ts"] if fit else None,
        bright_richness=fit["richness"] if fit else None,
        counts=results,
        conditions=env,
        top=source_quality,
        proof=proof,
        image_receipt=images,
        spatial_density=results["stars"]["off"] / offarea if offarea else None,
    )
    write_json(dest, out)
    return num


if __name__ == "__main__":
    import sys

    pilot = sys.argv[1] == "pilot"
    (OUT / "measurements").mkdir(exist_ok=True)
    rows = [
        r
        for r in read(OUT / "bindings.private.json")
        if (r["control"] or r["number"] in PILOT)
        and pilot
        or not pilot
        and (r["control"] or r["assessment"] == "1" or r["number"] in DIAGNOSTIC_NUMBERS)
    ]
    with ProcessPoolExecutor(int(sys.argv[2]) if len(sys.argv) > 2 else 1) as pool:
        for num in pool.map(measure, rows):
            print(num, flush=True)
