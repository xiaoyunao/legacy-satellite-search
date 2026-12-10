"""Expanded common-aperture, mask-normalized gr profiles and conditional luminosities."""

import hashlib
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import ndtr
from scipy.optimize import minimize
from scipy.spatial import cKDTree
from ls_satsearch.search import CMD, load_isochrone
from ls_satsearch.run import write_json, read_csv, write_csv, sha
from scripts.v15_candidate import OUT, OLD, bindings, read
from scripts.v14_post_photometry import local_data, richness
from scripts.v14_post_images import measure as inspect_images
from scripts.v14_post_review import DATA


def plummer(r, rh):
    return (1 + (r / rh) ** 2) ** -2 / (np.pi * rh**2)


def select_targets():
    rows = read_csv(OUT / "joined.csv")
    trial = []
    for r in rows:
        p = OUT / "joint" / (r["number"] + ".json")
        if not p.exists():
            continue
        ctl = read(p)
        b = read(OUT / "local" / (r["number"] + ".json"))
        if (
            ctl["N"] >= 16
            and ctl["k"] == 0
            and all(b["checks"].values())
            and b["dual_cmd_excess"] > 0
            and b["bright_cmd_excess"] > 0
        ):
            trial.append(
                (min(float(r["drop3"]), float(r["brighter_TS"]), b["dual_matched_TS"] or 0), r["number"])
            )
    old = [
        r["number"] for r in rows if r["disposition"] == "photometric_follow_up" and r["assessment"] == "1"
    ]
    selected = old + [n for _, n in sorted(trial, reverse=True) if n not in old][: 10 - len(old)]
    write_json(
        OUT / "shortlist_ids.json",
        dict(chosen=selected, passing=[n for _, n in sorted(trial, reverse=True)], prior=old),
    )
    return selected


def profiles(row, *, extend=None, template_pair=None):
    number = row["number"]
    dest = OUT / "cards"
    out = dest / (number + ".json")
    if out.exists() and read(out).get("lum_version") == 2:
        return
    local = read(OUT / "local" / (number + ".json"))
    m = read(OLD / "measurements" / (number + ".json"))
    joint = read(OUT / "joint" / (number + ".json"))
    f, area, raw, s, valid, mags, model, cfg, ids = local_data(row, max(36, 12 * m["rh"]))
    template = DATA / "resources" / cfg["isochrone"]
    sdss = OUT / "sdss.dat"
    if template_pair is not None:
        template, sdss = template_pair
        model = load_isochrone(template)
    x, y = f.xy(m["ra"], m["dec"])
    rh = m["rh"]
    d0 = m["dm"]
    sx = s[:, 0] - x
    sy = s[:, 1] - y
    rad = np.hypot(sx, sy)
    extent = max(4.0, 5 * rh)
    pix = 2 * f.limit / len(area)
    axis = (np.arange(len(area)) + 0.5) * pix - f.limit
    ix = np.flatnonzero(abs(axis - x) <= max(extent, 6 * rh) + pix)
    iy = np.flatnonzero(abs(axis - y) <= max(extent, 6 * rh) + pix)
    gx, gy = np.meshgrid(axis[ix] - x, axis[iy] - y)
    gx = gx[area[np.ix_(iy, ix)]]
    gy = gy[area[np.ix_(iy, ix)]]
    rr = np.hypot(gx, gy)
    ann = (rr > 3.5 * rh) & (rr <= 6 * rh)
    starann = (rad > 3.5 * rh) & (rad <= 6 * rh)
    quadrant = lambda a, b: (a >= 0).astype(int) + 2 * (b >= 0)
    gs = np.isin(quadrant(gx, gy), local["dual_sectors"])
    ss = np.isin(quadrant(sx, sy), local["dual_sectors"])
    bg = [starann.sum() / (ann.sum() * pix**2), (starann & ss).sum() / ((ann & gs).sum() * pix**2)]

    # Fixed aperture for every hypothesis. Sub-pixel quadrature preserves parent mask states.
    def points(sub):
        px = []
        py = []
        for i in range(sub):
            for j in range(sub):
                a = gx + pix * ((i + 0.5) / sub - 0.5)
                b = gy + pix * ((j + 0.5) / sub - 0.5)
                ok = np.hypot(a, b) <= extent
                px.extend(a[ok])
                py.extend(b[ok])
        return np.asarray(px), np.asarray(py)

    a, b = points(2)
    c, e = points(4)
    use = rad <= extent
    cmd = CMD(s, model, cfg)
    dms = np.arange(d0 - 1, d0 + 1.01, 0.25)
    weights = {dm: cmd.weights(dm)[1][use] for dm in dms}
    grid = []
    radii = np.array([0.3, 0.5, 0.7, 1.0, 1.4, 2.0, 3.0]) * rh
    offsets = [
        (i * rh * 0.5, j * rh * 0.5)
        for i, j in [(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, 1), (1, -1), (-1, -1)]
    ]
    from itertools import product
    from functools import lru_cache

    @lru_cache(maxsize=256)
    def spatial(dx, dy, radius):
        r2 = np.hypot(a - dx, b - dy)
        r4 = np.hypot(c - dx, e - dy)
        integ = plummer(r4, radius).sum() * (pix / 4) ** 2
        residual = abs(plummer(r2, radius).sum() * (pix / 2) ** 2 - integ) / integ
        sp = plummer(np.hypot(sx[use] - dx, sy[use] - dy), radius)
        return integ, residual, sp

    def evaluate(nodes):
        for dx, dy, radius, dm in nodes:
            integ, residual, sp = spatial(dx, dy, radius)
            if dm not in weights:
                weights[dm] = cmd.weights(dm)[1][use]
            for h, bgden in enumerate(bg):
                ts, n = richness(sp * weights[dm] / bgden, integ)
                grid.append(dict(dm=dm, rh=radius, dx=dx, dy=dy, bg=h, ts=ts, n=n,
                                 I=integ, quadrature=residual))

    boundary_info = None
    if extend is None:
        evaluate((dx, dy, radius, dm) for dx, dy in offsets for radius, dm in product(radii, dms))
    else:
        grid, boundary_info = extend(evaluate, grid, rh, d0, pix, extent, weights, cmd, use)
    write_csv(OUT / "grids" / (number + ".csv"), grid)
    best = [max((v for v in grid if v["bg"] == h), key=lambda v: v["ts"]) for h in range(2)]
    ds = lambda dm: 10 ** ((dm - 10) / 5)

    def physical(v):
        return ds(v["dm"]) * 1000 * np.deg2rad(v["rh"] / 60)

    intervals = []
    for h, opt in enumerate(best):
        near = [v for v in grid if v["bg"] == h and v["ts"] >= opt["ts"] - 2.3]
        intervals.append(
            {
                k: [float(min(vals)), float(max(vals))]
                for k, vals in [
                    ("dm", [v["dm"] for v in near]),
                    ("rh", [v["rh"] for v in near]),
                    ("rh_pc", list(map(physical, near))),
                    ("dx", [v["dx"] for v in near]),
                    ("dy", [v["dy"] for v in near]),
                ]
            }
        )

    def probability(v):
        spatial = plummer(np.hypot(sx[use] - v["dx"], sy[use] - v["dy"]), v["rh"])
        z = v["n"] * spatial * weights[v["dm"]] / bg[v["bg"]]
        return z / (1 + z)

    # Associate the two photometric systems at the same initial mass on the same isochrone.
    def mass(path):
        hd = next(
            line[1:].split()
            for line in open(path)
            if line.startswith("#") and "M_ini" in line and "int_IMF" in line
        )
        return np.loadtxt(path, usecols=[hd.index("M_ini"), hd.index("int_IMF")])

    nat, imf, _ = model
    same = mass(template)
    other = mass(sdss)
    aligned = same.shape == other.shape and np.allclose(same, other, atol=1e-6, rtol=1e-6)
    rng = np.random.default_rng(int.from_bytes(hashlib.sha256(number.encode()).digest()[:4], "big"))
    result = {}
    lc = []
    if aligned:
        phot = load_isochrone(sdss)[0]
        v_abs = phot[:, 0] - 0.5784 * (phot[:, 0] - phot[:, 1]) - 0.0038
        lum = 10 ** (-0.4 * v_abs)
        cap = np.minimum(np.array([cfg["g_max"], cfg["r_max"]]) - 0.65, np.array(local["g_r_5sigma"]) - 0.8)
        bright = (s[use, 2:4] <= cap).all(axis=1)
        for h in range(2):
            sub = [v for v in grid if v["bg"] == h]
            w = np.exp([(v["ts"] - best[h]["ts"]) / 2 for v in sub])
            w /= w.sum()
            for j in rng.choice(len(sub), 300, p=w):
                v = sub[j]
                dm = v["dm"]
                pr = probability(v)
                chosen = np.flatnonzero(bright)[rng.random(bright.sum()) < pr[bright]]
                k = len(chosen)
                predicted = nat + dm
                flux = lambda mag: 10 ** ((22.5 - mag) / 2.5)
                sig = np.hypot(flux(np.array(local["g_r_5sigma"])) / 5, 0.025 / 1.08574 * flux(predicted))
                selection = ndtr((flux(predicted) - flux(cap)) / sig).prod(axis=1)
                comp = rng.uniform(0.8, 1)
                rate = rng.gamma(k + 0.5) / (v["I"] * comp * np.dot(imf, selection))
                miss = 1 - np.clip(v["I"] * comp * selection, 0, 1)
                total = np.dot(rng.poisson(rate * imf * miss), lum)
                for star in s[use][chosen]:
                    logp = np.log(np.maximum(imf, 1e-300)) - 0.5 * np.sum(
                        ((predicted - star[2:4]) / np.hypot(star[4:6], 0.045)) ** 2, axis=1
                    )
                    prob = np.exp(logp - logp.max())
                    total += lum[rng.choice(len(lum), p=prob / prob.sum())]
                if total > 0:
                    mv = -2.5 * np.log10(total)
                    lc.append([mv, mv + dm + 2.5 * np.log10(2 * np.pi * (v["rh"] * 60) ** 2)])
        result = dict(
            MV=np.percentile(np.array(lc)[:, 0], [16, 50, 84]).tolist(),
            muV=np.percentile(np.array(lc)[:, 1], [16, 50, 84]).tolist(),
            bright_limits=cap.tolist(),
            bright_expected_members=float(probability(best[0])[bright].sum()),
            model="conditional on fixed IMF and 0.8–1 bright morphological completeness, gr and SDSS matched PARSEC nodes; Lupton V; finite IMF draws",
        )
    opt = best[0]
    pr = probability(opt)
    ra, dec = f.sky(x + opt["dx"], y + opt["dy"])
    idx = np.flatnonzero(use)
    imp = -np.log1p(-np.minimum(pr, 1 - 1e-14))
    order = np.argsort(-imp)
    keep = order[: max(3, (pr > 0.5).sum(), 1 + np.searchsorted(np.cumsum(imp[order]), 0.9 * imp.sum()))]
    memberfile = OUT / "members" / (number + ".npz")
    # Use expanded profile membership for native pixel checks; convert structured IDs to numeric triples.
    numeric = np.stack([ids[idx][col] for col in ("RELEASE", "BRICKID", "OBJID")], axis=1)
    np.savez_compressed(memberfile, source_ids=numeric, probability=pr)
    row = dict(row, member=str(memberfile), mode=dict(row["mode"], fit_dm=opt["dm"]))
    inspect_images(row, directory=OUT, cumulative=True)
    inspect_images(row, True, directory=OUT, cumulative=True)
    native = read(OUT / "images" / (number + ".json"))
    zdata = read(OUT / "z" / (number + ".json"))
    rx, ry = f.xy(raw["RA"], raw["DEC"])
    tree = cKDTree(np.column_stack([rx, ry]))
    near = tree.query(s[idx[keep], :2], k=2)[0][:, 1] * 60
    png = dest / (number + ".png")
    fig, ax = plt.subplots(2, 2, figsize=(8, 7), layout="constrained")
    ax[0, 0].scatter(sx[use], sy[use], c=pr, s=5, cmap="viridis", vmin=0, vmax=1)
    ax[0, 0].set(aspect="equal", xlabel="east (arcmin)", ylabel="north (arcmin)")
    col = s[:, 2] - s[:, 3]
    ax[0, 1].scatter(col[use], s[use, 2], c=pr, s=7, cmap="viridis", vmin=0, vmax=1)
    ax[0, 1].scatter(model[2][::5, 0] - model[2][::5, 1], model[2][::5, 0] + opt["dm"], s=0.4, c="maroon")
    ax[0, 1].set(xlim=(-0.5, 1.5), ylim=(24, 15), xlabel="(g−r)₀", ylabel="g₀")
    inner = rad <= 1.5 * rh
    edge = [np.linspace(-0.5, 1.5, 16), np.linspace(15, 24, 22)]

    def hist(mask):
        return np.histogram2d(col[mask], s[mask, 2], bins=edge)[0]

    delta = hist(inner) - hist(starann & ss) * ((rr <= 1.5 * rh).sum() / (ann & gs).sum())
    scale = max(1, abs(delta).max())
    ax[1, 0].pcolormesh(*edge, delta.T, cmap="RdBu_r", vmin=-scale, vmax=scale)
    ax[1, 0].set(ylim=(24, 15), xlabel="(g−r)₀", ylabel="g₀", title="Core − matched background")
    edges = np.linspace(0, extent, 9)
    aa = np.histogram(rr, edges)[0] * pix**2
    counts = np.histogram(rad, edges)[0]
    good = aa > 0
    mid = (edges[1:] + edges[:-1]) / 2
    ax[1, 1].errorbar(
        mid[good], counts[good] / aa[good], yerr=np.sqrt(counts[good] + 0.5) / aa[good], fmt="o"
    )
    ax[1, 1].axhline(bg[0])
    ax[1, 1].axhline(bg[1], ls=":")
    ax[1, 1].set(xlabel="Radius from seed (arcmin)", ylabel="PSF sources / arcmin²")
    fig.suptitle(number + "   LS gr characterization")
    fig.savefig(png, dpi=130)
    plt.close(fig)
    rec = dict(
        lum_version=2,
        extension=boundary_info,
        template_sha=sha(template),
        sdss_sha=sha(sdss),
        number=number,
        ra=float(ra),
        dec=float(dec),
        best=best,
        profile=intervals,
        distance_kpc=ds(opt["dm"]),
        rh_pc=physical(opt),
        boundary=any(
            v["dm"] in (dms[0], dms[-1]) or v["rh"] in (radii[0], radii[-1]) or v["dx"] != 0 or v["dy"] != 0
            for v in best
        ),
        aligned=bool(aligned),
        lum=result,
        center_to_seed_arcmin=float(np.hypot(opt["dx"], opt["dy"])),
        covered_fraction=native["fraction"],
        members_requested=native["requested"],
        members_bound=native["bound"],
        member_sha=sha(memberfile),
        nearest_arcsec_min=float(near.min()),
        native_bad=sum(
            v["rms_residual_noise"] > 2 and v["fractional_abs_residual"] > 0.5
            for star in native["sources"]
            for band in "gr"
            if (v := star.get(band))
        ),
        z_pull=[v["z"]["pull"] for v in zdata["sources"] if v.get("z") and v["z"]["status"] == "measured"],
        k=joint["k"],
        N=joint["N"],
    )
    write_json(out, rec)


if __name__ == "__main__":
    for folder in ["members", "images", "z", "cards", "grids"]:
        (OUT / folder).mkdir(exist_ok=True)
    nums = select_targets()
    rows = bindings()
    with ProcessPoolExecutor(3) as pool:
        list(pool.map(profiles, [rows[n] for n in nums]))
