"""Conditional spatial–CMD inference for fixed DR11 positions."""

import hashlib
from itertools import product
from pathlib import Path

import numpy as np
from scipy.special import logsumexp, ndtr
from numpy.polynomial.legendre import leggauss

from ls_satsearch.search import CMD, load_isochrone
from scripts.v14_post_photometry import local_data
from scripts.v15_profiles import plummer
from scripts.v14_post_review import DATA, read

RICHNESS_SCALE = 50.0
RICHNESS_LIMIT = 1000.0


def interval(x, w):
    order = np.argsort(x)
    x, w = np.asarray(x)[order], np.asarray(w)[order]
    return np.interp([0.16, 0.5, 0.84], np.cumsum(w) - w / 2, x).tolist()


def richness_rule(order):
    # Integrate on log(1+n), then apply the Jacobian and exponential rate prior.
    nodes, weights = leggauss(order)
    u = (nodes + 1) * np.log1p(RICHNESS_LIMIT) / 2
    n = np.expm1(u)
    lw = (
        np.log(weights * np.log1p(RICHNESS_LIMIT) / 2 / RICHNESS_SCALE)
        + u
        - n / RICHNESS_SCALE
    )
    return n, lw


def table(path):
    header = next(
        line[1:].split()
        for line in path.read_text().splitlines()
        if line.startswith("#") and "int_IMF" in line and "M_ini" in line
    )
    return header, np.loadtxt(path)


def models(scan, archive, migration):
    cfg = scan["config"]
    original = DATA / "resources" / cfg["isochrone"]
    survey = cfg.get("region", "south")
    paths = [(original, migration / "sdss.dat")]
    # The archive has validated DECam native templates. BASS alternatives are not validated.
    if survey == "south":
        paths.extend(
            (
                archive / "templates" / f"des-{key}.dat",
                archive / "templates" / f"sdss-{key}.dat",
            )
            for key in ("10-00010", "12-00020")
        )
    for native, sdss in paths:
        if not sdss.is_file() and native == original:
            sdss = archive / "templates/sdss-12-00010.dat"
        model = load_isochrone(native)
        nh, nt = table(native)
        sh, st = table(sdss)
        match = len(nt) == len(st) and np.allclose(
            nt[:, nh.index("M_ini")], st[:, sh.index("M_ini")], atol=1e-6, rtol=1e-6
        )
        v = None
        if match:
            g, r = load_isochrone(sdss)[0].T
            v = 10 ** (-0.4 * (g - 0.5784 * (g - r) - 0.0038))
        yield native, model, v


def likelihood(q, support, n, prior):
    return np.log1p(q[:, None] * n).sum(axis=0) - support * n + prior


def process(row, binding, archive, migration, convergence=False, common_grid=None, expand_radius=False):
    scan = read(binding["scan"])
    f, valid, raw, stars, _, _, _, cfg, ids = local_data(binding, 52)
    ra0, dec0 = [float(binding["mode"][k]) for k in ("fit_ra_deg", "fit_dec_deg")]
    x, y = f.xy(ra0, dec0)
    radius = float(row.get("radius_arcmin") or binding["mode"]["fit_rh_arcmin"])
    dm0 = float(row.get("profile_dm") or binding["mode"]["fit_dm"])
    extent = max(4.0, min(18.0, 6 * radius))
    pix = 2 * f.limit / len(valid)
    axis = (np.arange(len(valid)) + 0.5) * pix - f.limit
    i, j = (np.flatnonzero(abs(axis - co) <= extent + pix) for co in (x, y))
    mx, my = np.meshgrid(axis[i] - x, axis[j] - y)
    keep = valid[np.ix_(j, i)]
    mx, my = mx[keep], my[keep]
    sx, sy = stars[:, 0] - x, stars[:, 1] - y
    rad = np.hypot(sx, sy)
    use = rad <= extent
    if not use.any():
        raise ValueError("empty on aperture")
    # Same annulus convention as the prior work, with a minimum useful off-area.
    ann_in, ann_out = max(3.5 * radius, 2.0), max(6 * radius, 5.0)
    i, j = (np.flatnonzero(abs(axis - co) <= ann_out + pix) for co in (x, y))
    ax, ay = np.meshgrid(axis[i] - x, axis[j] - y)
    rr = np.hypot(ax, ay)
    am = valid[np.ix_(j, i)] & (rr > ann_in) & (rr <= ann_out)
    off = (rad > ann_in) & (rad <= ann_out)
    sector = lambda a, b: 2 * (a >= 0) + (b >= 0)
    scores = []
    for part in range(4):
        part_area = ((sector(ax, ay) == part) & am).sum() * pix**2
        part_n = ((sector(sx, sy) == part) & off).sum()
        if part_area > 1:
            scores.append((part_n / part_area, part_n, part_area))
    if len(scores) < 2 or sum(a[1] for a in scores) < 3:
        raise ValueError("insufficient valid local background")
    scores.sort()
    mid = scores[1:-1] or scores
    backgrounds = [
        (sum(a[1] for a in g) + 0.5) / sum(a[2] for a in g) for g in (scores, mid)
    ]
    east, north = sx[use], sy[use]
    starlist = stars[use]
    weights = {}
    physical_min = max(pix / 2, radius * 0.24)
    upper = max(physical_min * 1.2, min(extent * 0.67, radius * 3.5))
    if expand_radius:
        physical_min = max(pix / 4, physical_min * .45)
        upper = min(extent, upper * 1.8)
    rb = np.linspace(np.log(physical_min), np.log(upper), 13 if expand_radius else 9)
    radii = np.exp((rb[:-1] + rb[1:]) / 2)
    dm_step = 0.25
    dms = dm0 + np.arange(-6, 7) * dm_step
    if common_grid is not None:
        dms = np.asarray(common_grid, dtype=float)
    # Equal quadrature cells in DM, log radius and center. Backgrounds stay conditional.
    shifts = np.array([-1, 0, 1]) * min(radius * 0.60, extent / 5)
    spatial = []
    n, log_prior = richness_rule(48)
    n2, log_prior2 = richness_rule(96)

    def pixels(sub):
        off = (np.arange(sub) + 0.5) * pix / sub - pix / 2
        mxs = (mx[:, None, None] + off[None, :, None] + np.zeros((1, 1, sub))).ravel()
        mys = (my[:, None, None] + off[None, None, :] + np.zeros((1, sub, 1))).ravel()
        take = np.hypot(mxs, mys) <= extent
        return mxs[take], mys[take]

    gx, gy = pixels(4)
    for dx, dy, rh in product(shifts, shifts, radii):
        integral = plummer(np.hypot(gx - dx, gy - dy), rh).sum() * (pix / 4) ** 2
        spatial.append(
            (dx, dy, rh, integral, plummer(np.hypot(east - dx, north - dy), rh))
        )
    outputs = []
    available = list(models(scan, archive, migration))
    rng = np.random.default_rng(
        int.from_bytes(hashlib.sha256(row["number"].encode()).digest()[:8], "big")
    )
    srcids = ids[use]
    for path, m, lum in available:
        population = CMD(stars, m, cfg)
        for dm in dms:
            weights[path, dm] = population.weights(dm)[1][use]
    depth = []
    for band in "GR":
        dp = raw["PSFDEPTH_" + band]
        trans = raw["MW_TRANSMISSION_" + band]
        keep = (dp > 0) & (trans > 0)
        depth.append(
            np.nanmedian(22.5 - 2.5 * np.log10(5 / np.sqrt(dp[keep]) / trans[keep]))
        )
    noise = 10 ** ((22.5 - np.array(depth)) / 2.5) / 5
    lim = 10 ** ((22.5 - np.array([cfg["g_max"], cfg["r_max"]])) / 2.5)
    for bg in backgrounds:
        grid = []
        for path, m, v in available:
            for dm, si in product(dms, range(len(spatial))):
                dx, dy, rh, integral, sp = spatial[si]
                q = sp * weights[path, dm] / bg
                lp = likelihood(q, integral, n, log_prior)
                grid.append((path, dm, si, lp))
        tensor = np.array([g[3] for g in grid])
        z = logsumexp(tensor)
        w = np.exp(logsumexp(tensor, axis=1) - z)
        best = grid[int(np.argmax(w))]
        best_sp = spatial[best[2]]
        near = (np.array([g[1] for g in grid]) - dms[0] < 1e-8) | (
            np.array([g[1] for g in grid]) == dms[-1]
        )
        dms_grid = np.array([g[1] for g in grid])
        rh_grid = np.array([spatial[g[2]][2] for g in grid])
        dem = 10 ** ((dms_grid - 10) / 5)
        mv = {str(c): [] for c in (0.8, 0.9, 1.0)}
        samples = rng.choice(tensor.size, 220, p=np.exp(tensor.ravel() - z))
        p = np.zeros(len(starlist))
        for index in samples:
            gi, ni = divmod(int(index), len(n))
            path, dm, si, _ = grid[gi]
            _, _, rh, integral, sp = spatial[si]
            q = sp * weights[path, dm] / bg
            pp = n[ni] * q / (1 + n[ni] * q)
            p += pp / len(samples)
            _, m, lum = next(v for v in available if v[0] == path)
            if lum is None:
                continue
            nat, imf, _ = m
            mag = nat + dm
            flux = 10 ** ((22.5 - mag) / 2.5)
            efficiency = ndtr(
                (flux - np.maximum(lim, 5 * noise)) / np.hypot(noise, 0.045 * flux)
            ).prod(axis=1)
            observed = rng.random(len(pp)) < pp
            light = 0.0
            for star in starlist[observed]:
                lp = np.log(np.maximum(imf, 1e-300)) - 0.5 * np.sum(
                    ((mag - star[2:4]) / np.hypot(star[4:6], 0.045)) ** 2, axis=1
                )
                light += lum[rng.choice(len(lum), p=np.exp(lp - logsumexp(lp)))]
            for c in (0.8, 0.9, 1.0):
                alpha = np.dot(imf, c * efficiency)
                missing = (
                    n[ni] * imf * (1 - np.clip(c * integral * efficiency, 0, 1)) / alpha
                )
                total = light + np.dot(rng.poisson(missing), lum)
                if total > 0:
                    vmag = -2.5 * np.log10(total)
                    mv[str(c)].append(
                        (vmag, vmag + dm + 2.5 * np.log10(2 * np.pi * (60 * rh) ** 2))
                    )
        dist_mass = [[float(dm), float(w[dms_grid == dm].sum())] for dm in dms]
        elliptic = None
        if p.sum() >= 15 and best_sp[2] >= 2 * pix:
            # Compare shape conditional on the fiducial center/DM/geometric-mean radius.
            dx, dy, rh, _, _ = best_sp
            elliptic = []
            for ratio, ang in product((1.0, 0.8, 0.6, 0.4), np.arange(0, 180, 30)):
                if ratio == 1 and ang:
                    continue
                c, s = np.cos(np.deg2rad(ang)), np.sin(np.deg2rad(ang))

                def ellipse(a, b):
                    return plummer(
                        np.hypot(
                            ((a - dx) * s + (b - dy) * c) * np.sqrt(ratio),
                            ((a - dx) * c - (b - dy) * s) / np.sqrt(ratio),
                        ),
                        rh,
                    )

                q = ellipse(east, north) * weights[best[0], best[1]] / bg
                integral = ellipse(gx, gy).sum() * (pix / 4) ** 2
                elliptic.append(
                    [
                        ratio,
                        int(ang),
                        rh / np.sqrt(ratio),
                        float(logsumexp(likelihood(q, integral, n, log_prior))),
                    ]
                )
        opt_q = best_sp[4] * weights[best[0], best[1]] / bg
        fine_delta = float(
            logsumexp(likelihood(opt_q, best_sp[3], n2, log_prior2))
            - logsumexp(best[3])
        )
        otherx, othery = pixels(2)
        compare_integral = (
            plummer(
                np.hypot(otherx - best_sp[0], othery - best_sp[1]), best_sp[2]
            ).sum()
            * (pix / 2) ** 2
        )
        outputs.append(
            dict(
                dm=interval(dms_grid, w),
                distance_kpc=interval(dem, w),
                rh_arcmin=interval(rh_grid, w),
                rh_pc=interval(dem * 1000 * np.deg2rad(rh_grid / 60), w),
                richness=interval(n, np.exp(logsumexp(tensor, axis=0) - z)),
                best_center=list(map(float, f.sky(x + best_sp[0], y + best_sp[1]))),
                center_offset_east=interval([spatial[g[2]][0] for g in grid], w),
                center_offset_north=interval([spatial[g[2]][1] for g in grid], w),
                template_masses={
                    k.name: float(w[[g[0] == k for g in grid]].sum())
                    for k, _, _ in available
                },
                dm_nodes=dist_mass,
                dm_edge_mass=float(w[near].sum()),
                radius_edge_mass=float(
                    w[(rh_grid == radii[0]) | (rh_grid == radii[-1])].sum()
                ),
                nearest_size_edges_arcmin=[float(physical_min), float(upper)],
                richness_quadrature_delta_log_z=fine_delta,
                mask_quadrature_relative_delta=float(
                    abs(compare_integral / best_sp[3] - 1)
                ),
                expected_members=float(p.sum()),
                background_density=float(bg),
                conditional_shape_grid=elliptic,
                luminosity={
                    c: dict(
                        draws=len(a),
                        MV=np.percentile(a, [16, 50, 84], axis=0)[:, 0].tolist(),
                        muV=np.percentile(a, [16, 50, 84], axis=0)[:, 1].tolist(),
                    )
                    for c, a in mv.items()
                    if a
                },
            )
        )
        outputs[-1]["log_evidence_vs_field"] = float(z - np.log(len(grid)))
        if common_grid is not None:
            outputs[-1]["by_distance"] = []
            conditional_p = []
            for dm in dms:
                choose = np.flatnonzero(dms_grid == dm)
                local = tensor[choose]
                mass = np.exp(local - logsumexp(local))
                # Integrate over the same radius, center, population and richness priors.
                sampled = rng.choice(mass.size, 96, p=mass.ravel())
                prob = np.zeros(len(starlist))
                for index in sampled:
                    selected, ni = divmod(int(index), len(n))
                    path, _, si, _ = grid[choose[selected]]
                    nq = n[ni] * spatial[si][4] * weights[path, dm] / bg
                    prob += nq / (1 + nq)
                conditional_p.append(prob / len(sampled))
                marginal = mass.sum(axis=1)
                outputs[-1]["by_distance"].append(dict(
                    dm=float(dm), rh_arcmin=interval(rh_grid[choose], marginal),
                    richness=interval(n, mass.sum(axis=0)),
                    log_evidence=float(logsumexp(local) - np.log(len(choose))),
                ))
        if len(outputs) == 1:
            member_data = dict(
                source_id=np.stack([srcids[k] for k in srcids.dtype.names], axis=1),
                ra_dec=np.array(f.sky(starlist[:, 0], starlist[:, 1])).T,
                gr=starlist[:, 2:4],
                probability=p,
            )
            if common_grid is not None:
                member_data["membership_by_dm"] = np.asarray(conditional_p, dtype="f4")
    if common_grid is not None:
        member_data.update(errors_gr=starlist[:, 4:6], distance_nodes=dms)
    return (
        dict(
            status="measured",
            conditional_backgrounds=outputs,
            grid_extent_arcmin=extent,
            n_input_stars=int(use.sum()),
            aperture_center=[ra0, dec0],
        ),
        member_data,
    )
