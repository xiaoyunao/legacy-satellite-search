"""Measure common-bright and dual-band sector responses for all retained positions."""

import numpy as np
from scipy.special import ndtr
from concurrent.futures import ProcessPoolExecutor
from scripts.v15_candidate import bindings, OUT, OLD, read
from scripts.v14_post_photometry import local_data, median, richness
from scripts.v14_review_science import saved_members
from ls_satsearch.search import CMD
from ls_satsearch.run import write_json, read_csv


def checks(m):
    c = m["counts"]
    return dict(
        drop3=m["drop3"] >= 4,
        neff=m["neff"] >= 4,
        coverage=m["coverage"] >= 0.75,
        matched_TS=(m["matched_ts"] or 0) >= 4,
        brighter_TS=(m["bright_ts"] or 0) >= 4,
        core_cmd=c["cmd"]["on"] >= 5,
        positive_full=c["cmd"]["excess"] > 0,
        positive_matched=c["cmd"]["matched_excess"] > 0,
        positive_bright=c["bright_cmd"]["matched_excess"] > 0,
        extended_contrast=c["ext_cmd"]["matched_excess"] < c["cmd"]["matched_excess"],
        top3_quality=sum(
            p.get("FRACFLUX_R", 0) > 1 or p.get("FRACMASKED_R", 0) > 0.5 or p.get("FITBITS", 0) % 2 == 1
            for p in m["top"]
        )
        <= 1,
    )


def measure(row, *, source=local_data):
    n = row["number"]
    path = OUT / "local" / (n + ".json")
    if path.exists():
        return
    m = read(OLD / "measurements" / (n + ".json"))
    r = m["rh"]
    mu = m["dm"]
    f, area, raw, s, valid, mags, model, cfg, ids = source(row, max(18, 7 * r) + 0.5)
    x, y = f.xy(m["ra"], m["dec"])
    xx, yy = f.xy(raw["RA"], raw["DEC"])
    xx -= x
    yy -= y
    rad = np.hypot(xx, yy)
    on = rad <= 1.5 * r
    off = (rad > 3.5 * r) & (rad <= 6 * r)
    q = (xx >= 0).astype(int) + 2 * (yy >= 0)
    grid = (np.arange(len(area)) + 0.5) * 2 * f.limit / len(area) - f.limit
    i = np.flatnonzero(abs(grid - x) <= 6 * r)
    j = np.flatnonzero(abs(grid - y) <= 6 * r)
    a = grid[i][None, :] - x
    b = grid[j][:, None] - y
    rq = np.hypot(a, b)
    pix = (2 * f.limit / len(area)) ** 2
    support = area[np.ix_(j, i)]
    gq = (a >= 0).astype(int) + 2 * (b >= 0)
    d = []
    seeing = []
    rawdep = []
    for band in "GR":
        with np.errstate(divide="ignore", invalid="ignore"):
            dep = (
                22.5
                - 2.5 * np.log10(5 / np.sqrt(raw["PSFDEPTH_" + band]))
                + 2.5 * np.log10(raw["MW_TRANSMISSION_" + band])
            )
        d.append(median(dep[on]))
        seeing.append(median(raw["PSFSIZE_" + band][on]))
        rawdep.append(dep)
    costs = []
    for h in range(4):
        mask = off & (q == h)
        reg = (rq > 3.5 * r) & (rq <= 6 * r) & (gq == h)
        eff = pix * (support & reg).sum()
        vals = [median(dep[mask]) for dep in rawdep] + [median(raw["PSFSIZE_" + bnd][mask]) for bnd in "GR"]
        if eff > 0 and None not in vals + d + seeing:
            cost = (
                np.sum(abs(np.array(vals) - np.array(d + seeing)) / [0.35, 0.35, 0.3, 0.3])
                + abs(eff / (pix * reg.sum()) - m["coverage"]) / 0.25
            )
            costs.append((cost, h, eff))
    pair = sorted(costs)[:2]
    matched = off & np.isin(q, [v[1] for v in pair])
    bg = sum(v[2] for v in pair)
    psf = np.char.strip(raw["TYPE"].astype("U")) == "PSF"
    ok = valid & (on | off)
    loc = np.zeros(len(raw), bool)
    err = np.column_stack(
        [1.085736 / (raw["FLUX_" + k][ok] * np.sqrt(raw["FLUX_IVAR_" + k][ok])) for k in "GR"]
    )
    loc[ok] = CMD.top_hat(mags[ok], err, mu, model[2])
    cmd = ok & loc & psf
    # Direct standardization in g0 and local gr limiting depth. Use reference-background
    # CMD counts on overlapping bins only, report their observed support separately.
    binid = np.column_stack(
        [
            np.digitize(mags[:, 0], np.arange(17, 24, 0.75)),
            np.digitize(np.minimum(*rawdep), np.arange(21.0, 26.0, 0.5)),
        ]
    )
    scale = m["area_on"] / bg if bg else 0
    comparisons = {}
    for name, test in [("off_iso", ok & psf & ~loc), ("extended_iso", ok & ~psf & loc)]:
        excess = support_cmd = 0
        for z in np.unique(binid[matched & cmd], axis=0):
            bi = (binid == z).all(axis=1)
            nref = (bi & matched & cmd).sum()
            nb = (bi & matched & test).sum()
            if nb:
                excess += (nref / nb) * ((on & bi & test).sum() - nb * scale)
                support_cmd += int(nref)
        comparisons[name] = dict(
            matched_excess=float(excess),
            comparable_reference=int(support_cmd),
            total_reference=int((cmd & matched).sum()),
        )
    dens = (matched & ok & psf).sum() / bg if bg else 0
    mode = row["mode"]
    _, p, _ = saved_members(__import__("pathlib").Path(row["member"]), mode, ids)
    q0 = p / np.maximum(1 - p, 1e-15) / max(float(mode["richness"]), 1e-15)
    ts, strength = (
        richness(q0 * float(mode["bg_per_arcmin2"]) / dens, float(mode["profile_integral"]))
        if dens
        else (None, None)
    )
    native, imf, _ = model
    pred = native + mu
    preds = []
    for delta in (0, 0.5):
        v = np.ones(len(native))
        for bi, cap in enumerate([cfg["g_max"], cfg["r_max"]]):
            noise = np.clip(0.217 * np.power(10.0, np.clip(0.4 * (pred[:, bi] - d[bi]), -5, 5)), 0.025, 0.5)
            v *= ndtr((min(d[bi], cap - delta) - pred[:, bi]) / noise)
        preds.append(np.dot(imf, v))
    bright = np.all(mags <= [cfg["g_max"] - 0.5, cfg["r_max"] - 0.5], axis=1)
    v = dict(
        number=n,
        checks=checks(m),
        dual_matched_TS=ts,
        dual_sectors=[v[1] for v in pair],
        area=bg,
        g_r_5sigma=d,
        seeing=seeing,
        dual_cmd_excess=float((cmd & on).sum() - scale * (cmd & matched).sum()),
        bright_cmd_excess=float((cmd & bright & on).sum() - scale * (cmd & bright & matched).sum()),
        expected_bright_fraction=float(preds[1] / preds[0]),
        expected_model="IMF folded with two local flux-noise cuts; morphology response unknown",
        matched_morphology=comparisons,
    )
    write_json(path, v)


if __name__ == "__main__":
    (OUT / "local").mkdir(exist_ok=True)
    rs = bindings()
    take = [
        r["number"]
        for r in read_csv(OUT / "joined.csv")
        if r["assessment"] == "1" or r["number"] in ("28", "N140")
    ]
    with ProcessPoolExecutor(3) as pool:
        list(pool.map(measure, [rs[k] for k in take]))
