"""Summarize fixed physical objects and propagate distance and member uncertainty."""

from pathlib import Path
import csv, json, sys
import numpy as np
from scipy.special import logsumexp, ndtr
from scipy.signal import find_peaks
from scipy.ndimage import gaussian_filter1d
from scripts.v18_objects import (
    read,
    read_csv,
    write_json,
    ARCHIVE,
    MIGRATION,
    archive_binding,
    PAST,
)
from scripts.v18_inference import models, table
from scripts.v19_inventory import MASTER


def maybe(p):
    return read(p) if p.is_file() else {}


def basins(weights):
    # Resolve peaks at the template distance resolution. Retain raw node weights
    # when integrating basins on either side of a smoothed saddle.
    smooth = gaussian_filter1d(weights, 0.75, mode="nearest")
    peaks = list(find_peaks(np.r_[0, smooth, 0])[0] - 1)
    peaks = [p for p in peaks if weights[p] > 0.002 * weights.max()]
    cuts = [0]
    for l, h in zip(peaks, peaks[1:]):
        cuts.append(l + int(np.argmin(smooth[l : h + 1])) + 1)
    blocks = [
        np.arange(lo, hi) for lo, hi in zip(cuts, cuts[1:] + [len(weights)]) if hi > lo
    ]
    return sorted(blocks, key=lambda b: -weights[b].sum())


def interval(a):
    return np.quantile(a, [0.16, 0.5, 0.84]).tolist() if len(a) else [None] * 3


def velocity_update(rows, probs, dm, source_index):
    from scipy.stats import norm
    from itertools import product

    selected = []
    for t in rows:
        a = t["matches"][0]
        key = tuple(a["contributor"])
        if (
            key in source_index
            and a["reliable_RV"]
            and t["SPECTYPE"] == "STAR"
            and not t["ZWARN"]
        ):
            selected.append((source_index[key], a["VRAD"], a["VRAD_ERR"]))
    if len(selected) < 2:
        return np.zeros(len(dm)), []
    vgrid = np.linspace(-650, 650, 1301)
    base = norm.pdf(vgrid, scale=180)
    base /= base.sum()
    outputs = []
    notes = []
    for binary in (2.0, 10.0):
        logmass = []
        assign = []
        for bits in product((0, 1), repeat=len(selected)):
            lik = base.copy()
            terms = np.zeros(len(dm))
            for val, (idx, rv, err) in zip(bits, selected):
                p = np.clip(probs[:, idx], 1e-8, 1 - 1e-8)
                if val:
                    # Conditional halo velocity prior is shared by both hypotheses
                    # for a single star. Only velocity agreement can favor the pair.
                    spread = np.hypot(binary, err)
                    ratio = norm.pdf(vgrid, loc=rv, scale=spread) / norm.pdf(
                        rv, scale=np.hypot(180, spread)
                    )
                    lik *= ratio
                    terms += np.log(p)
                else:
                    terms += np.log1p(-p)
            logmass.append(terms + np.log(max(lik.sum(), 1e-300)))
            assign.append(bits)
        logmass = np.array(logmass)
        z = logsumexp(logmass, axis=0)
        post = np.exp(logmass - z).T @ np.array(assign)
        notes.append(
            dict(binary_kms=binary, joint_log_factor=z.tolist(), post=post.tolist())
        )
        outputs.append((z, post))
    for j, (idx, rv, err) in enumerate(selected):
        probs[:, idx] = outputs[1][1][:, j]
    return outputs[1][0], notes


def analyze(out, cid, g, rows, bind, criteria, page, spec):
    r = rows[g["anchor"]]
    obj = read(out / "fits" / (cid + ".json"))
    bg = obj["conditional_backgrounds"]
    with np.load(out / "stars" / (cid + ".npz")) as f:
        st = dict(f)
    dm = st["distance_nodes"]
    prior = st["membership_by_dm"].astype(float)
    sid = {tuple(k): i for i, k in enumerate(st["source_id"])}
    raw = np.array([[b["log_evidence"] for b in m["by_distance"]] for m in bg])
    w0 = np.exp(logsumexp(raw, axis=0) - logsumexp(raw))
    motion = maybe(out / "motion" / (cid + ".json"))
    factors = sum(
        (
            np.asarray(motion.get(k, np.zeros_like(dm)))
            for k in (
                "astrometric_log_factor",
                "colour_log_factor",
                "spectral_log_factor",
            )
        ),
        start=np.zeros_like(dm),
    )
    w = np.log(np.maximum(w0, 1e-300)) + factors
    w = np.exp(w - logsumexp(w))
    prob = prior.copy()
    if motion:
        with np.load(out / "motion" / (cid + ".npz")) as mf:
            assert np.array_equal(mf["source_id"], st["source_id"])
            prob = mf["p_after_colours"].astype(float)
        for k in motion["excluded_ids"]:
            prob[:, sid[tuple(k)]] = 0
        for j, k in enumerate(motion.get("used_ids", [])):
            i = sid[tuple(k)]
            post = np.asarray(motion["posterior"])[:, j]
            if motion.get("calibration_version", 2) < 3:
                from ls_satsearch.counterparts import member_after_association
                pa = np.asarray(motion["prior"])[:, j]
                association = np.divide(pa, prob[:, i], out=np.zeros_like(pa), where=prob[:, i] > 0)
                post = member_after_association(prob[:, i], np.clip(association, 0, 1), post)
            prob[:, i] = post
    matches = [t for t in spec if any(s["alias"] in g["aliases"] for s in t["matches"])]
    rvfactor, rvtests = velocity_update(matches, prob, dm, sid)
    factors += rvfactor
    logw = np.log(np.maximum(w0, 1e-300)) + factors
    w = np.exp(logw - logsumexp(logw))
    src = st["gr"]
    err = np.hypot(st["errors_gr"], 0.045)
    scan = read(bind["scan"])
    cfg = scan["config"]
    available = list(models(scan, ARCHIVE, MIGRATION))
    ap = np.asarray(obj["aperture_center"])
    cond = json.loads(r["conditions_core_off_matched"] or "{}")
    ebv = (cond.get("EBV") or [None])[0]
    if ebv is None:
        ebv = json.loads(r["independent_PS1_DR2_CMD"] or "{}").get("reddening_ebv")
    if ebv is None:
        from scripts.v19_phot import extinction

        ebv = extinction(out, cid, cfg.get("region", "south"))
    limits = np.array([cfg["g_max"], cfg["r_max"]])
    ab = (
        np.array([3.186, 2.14])
        if cfg.get("region") != "north"
        else np.array([3.258, 2.176])
    )
    mats = []
    for path, (nat, imf, _), light in available:
        hdr, t = table(path)
        phase = t[:, hdr.index("stage" if "stage" in hdr else "label")]
        ms = np.flatnonzero(phase < 2)
        to = nat[ms[np.argmin(np.diff(nat[ms], axis=1).ravel() * -1)]]
        mats.append((nat, imf / imf.sum(), light, to))
    rng = np.random.default_rng(int.from_bytes(cid.encode()[-4:], "big"))
    modes = []
    phot = {
        arm: maybe(out / "phot" / (cid + "-" + arm + ".json"))
        for arm in ("ps1", "sdss", "delve", "cadc")
    }
    conditional = raw + factors
    wbg = np.exp(conditional - logsumexp(conditional, axis=1)[:, None])
    for block in basins(w):
        mass = float(w[block].sum())
        peak = int(block[np.argmax(w[block])])
        trace = dict(
            peak_dm=float(dm[peak]),
            mass=mass,
            gr_mass=float(w0[block].sum()),
            background_mass=wbg[:, block].sum(1).tolist(),
            grid_limits=dm[block[[0, -1]]].tolist(),
        )
        if mass < 0.008 and modes:
            modes.append(trace)
            continue
        draws = []
        deep = []
        light_scen = [[], [], []]
        nbright = []
        for di in rng.choice(block, 180, p=w[block] / mass):
            ib = int(rng.integers(len(bg)))
            node = bg[ib]["by_distance"][di]
            templ = np.array([bg[ib]["template_masses"][v[0].name] for v in available])
            ti = rng.choice(len(mats), p=templ / templ.sum())
            nat, imf, v, to = mats[ti]
            offset = dm[di]
            D = 10 ** ((offset - 10) / 5)
            rh = np.interp(rng.random(), [0.16, 0.5, 0.84], node["rh_arcmin"])
            detected = rng.random(len(src)) < prob[di]
            gs = src[detected]
            ge = err[detected]
            mag = nat + offset
            frac = ndtr((limits - mag) / 0.15).prod(1)
            goals = to + offset + 1.2
            future = ndtr((goals - mag) / 0.18).prod(1)
            pdet = np.dot(imf, frac)
            pfut = np.dot(imf, future)
            observed_to = goals + (ab * ebv if ebv is not None else 0)
            expected = detected.sum() * pfut / max(0.001, 0.9 * pdet)
            deep.append([*observed_to, expected])
            nbright.append(int((gs[:, 1] < 20.5).sum()))
            draws.append([D, rh, rh * D * np.pi / 10.8, detected.sum()])
            if v is None:
                continue
            light = 0.0
            for star, e in zip(gs, ge):
                lp = np.log(np.maximum(1e-300, imf)) - 0.5 * (
                    ((mag - star) / e) ** 2
                ).sum(1)
                light += v[rng.choice(len(v), p=np.exp(lp - logsumexp(lp)))]
            for j, c in enumerate((0.8, 0.9, 1.0)):
                # Conditional luminosity of the population within the modeled aperture;
                # scale to the full Plummer profile using its effective fitted richness.
                aperture_fraction = np.clip(
                    prior[di].sum() / max(0.05, node["richness"][1]), 0.05, 1.0
                )
                lam = detected.sum() / max(0.0001, c * pdet * aperture_fraction)
                total = light + np.dot(
                    rng.poisson(lam * imf * (1 - aperture_fraction * c * frac)), v
                )
                if total > 0:
                    light_scen[j].append(-2.5 * np.log10(total))
        trace.update(
            distance=interval(np.array(draws)[:, 0]),
            radius=interval(np.array(draws)[:, 2]),
            theta=interval(np.array(draws)[:, 1]),
            members=interval(np.array(draws)[:, 3]),
            MV=[interval(v) for v in light_scen],
            forecast=np.quantile(deep, [0.16, 0.5, 0.84], axis=0).tolist(),
            bright=interval(nbright),
        )
        modes.append(trace)
    m = modes[0]
    pos = int(np.argmin(abs(dm - m["peak_dm"])))
    multi = any(
        v["mass"] > 0.1 and abs(v["peak_dm"] - m["peak_dm"]) >= 0.75 for v in modes[1:]
    )
    counts = [criteria[a]["status"] for a in g["aliases"]]
    stat = "pass" if "pass" in counts else "missing" if "missing" in counts else "fail"
    reasons = sorted(
        {
            k
            for a in g["aliases"]
            for branch in criteria[a]["branches"].values()
            for k, v in branch.items()
            if v is False
        }
    )
    matches = [t for t in spec if any(s["alias"] in g["aliases"] for s in t["matches"])]
    foreground = []
    for star in motion.get("matches", []):
        j = sid[tuple(star["contributor"])]
        if (
            star["quality"]
            and prior[pos, j] > 0.1
            and prob[pos, j] < 0.2 * prior[pos, j]
        ):
            foreground.append(star["SOURCE_ID"])
    pm = motion.get("mean_pm")
    motiontail = (
        (1 + motion["exceed"]) / (1 + motion["n_controls"])
        if motion.get("n_controls")
        else None
    )
    measures = [
        (q["control_tail"], a, q)
        for a, q in phot.items()
        if q.get("status") == "measured" and a != "delve" and q["control_n"] >= 8
    ]
    best = min(measures, key=lambda x: x[0]) if measures else (None, "", {})
    published = {
        v["alias"]
        for alias in g["aliases"]
        for v in json.loads(rows[alias]["reference_associations"] or "[]")
        if v["state"] == "position_and_distance_compatible"
    }
    ident = "|".join(sorted(name.replace("Munoz 1", "Muñoz 1") for name in published))
    nh = len(motion.get("excluded_ids", []))
    logb = float(
        logsumexp(
            np.log(np.maximum(w0, 1e-300))
            + motion.get("astrometric_log_factor", np.zeros_like(dm))
        )
    )
    clean = prob[pos].sum()
    initial = prior[pos].sum()
    kinematics = {}
    if pm:
        from astropy.coordinates import SkyCoord, Galactic, CartesianRepresentation
        from astropy import units as u

        # Transverse Galactocentric components use the projected Solar velocity;
        # the unobserved radial velocity cancels in the tangent plane.
        solar = SkyCoord(
            CartesianRepresentation([11.1, 248.0, 7.25] * u.kpc), frame=Galactic()
        ).icrs.cartesian.xyz.value
        a, d = np.deg2rad([g["ra"], g["dec"]])
        projection = (
            np.array(
                [
                    [-np.sin(a), np.cos(a), 0],
                    [-np.cos(a) * np.sin(d), -np.sin(a) * np.sin(d), np.cos(d)],
                ]
            )
            @ solar
        )
        for mode in modes:
            if "distance" not in mode:
                continue
            j = int(np.argmin(abs(dm - mode["peak_dm"])))
            scale = 4.74047 * 10 ** ((dm[j] - 10) / 5)
            transverse = scale * np.array(pm[j])
            mode["vhel_tangent"] = float(np.linalg.norm(transverse))
            mode["vGC_tangent"] = float(np.linalg.norm(transverse + projection))
            mode["pm_mean"] = pm[j]
            if motion.get("pm_covariance"):
                motion_draws = rng.multivariate_normal(
                    pm[j], motion["pm_covariance"][j], 1000
                )
                dis_draws = np.interp(
                    rng.random(1000), [0.16, 0.5, 0.84], mode["distance"]
                )
                vel = 4.74047 * dis_draws[:, None] * motion_draws
                mode["vhel_interval"] = interval(np.linalg.norm(vel, axis=1))
                mode["vGC_interval"] = interval(
                    np.linalg.norm(vel + projection, axis=1)
                )
    matched_stars = []
    for star in motion.get("matches", []):
        j = sid[tuple(star["contributor"])]
        matched_stars.append(
            dict(
                gaia=star["SOURCE_ID"],
                source=star["contributor"],
                p_initial=float(prior[pos, j]),
                p_final=float(prob[pos, j]),
                parallax=star["PARALLAX"],
                parallax_err=star["PARALLAX_ERROR"],
                pmra=star["PMRA"],
                pmdec=star["PMDEC"],
            )
        )
    bestmatch = (
        best[0] is not None
        and best[0] < 0.05
        and abs(best[2]["best_dm"] - m["peak_dm"]) <= 0.75
    )
    assessment = (
        "Published stellar system"
        if ident
        else (
            "Independent CMD and central excess support follow-up"
            if bestmatch
            else (
                "Nonstellar or foreground contributors reduce the evidence"
                if nh or foreground
                else (
                    "Local sequence with competing distance solutions"
                    if multi
                    else "Resolved concentration with unverified common sequence"
                )
            )
        )
    )
    ambiguity = (
        "Relative distance support"
        if multi
        else "Astrophysical foreground and finite comparison area"
    )
    if not motion:
        ambiguity = "Supplementary astrometry unavailable"
    if nh:
        ambiguity = "Nonstellar contamination and residual stellar sequence"
    lab = [page.get(a, a) for a in g["aliases"]]
    extlim = m["forecast"][1]
    from scipy.spatial import cKDTree

    xy = st["ra_dec"].copy()
    xy[:, 0] = ((xy[:, 0] - g["ra"] + 180) % 360 - 180) * np.cos(np.deg2rad(g["dec"]))
    xy[:, 1] -= g["dec"]
    eligible = prob[pos] > 0.20
    limits = [1.0, 15.0 * m["theta"][1]]
    if len(xy) > 1 and eligible.any():
        nearby = cKDTree(xy * 3600).query(xy[eligible] * 3600, k=2)[0][:, 1]
        limits.append(0.55 * np.percentile(nearby, 10))
    legacy = r.get("close_neighbor_arcsec") or r.get("nearest_companion_arcsec")
    if legacy and float(legacy) > 0:
        limits.append(0.55 * float(legacy))
    seeing = round(max(0.05, min(limits)), 2)
    row = dict(
        id=cid,
        review_aliases="|".join(lab),
        ra_deg=g["ra"],
        dec_deg=g["dec"],
        assessment=1,
        identity=ident,
        reference={"UNIONS 2": "arXiv:2611.34775", "Muñoz 1": "arXiv:1204.5750"}.get(
            ident, ""
        ),
        distance_kpc=m["distance"][1],
        distance_lo=m["distance"][0],
        distance_hi=m["distance"][2],
        rh_pc=m["radius"][1],
        rh_lo=m["radius"][0],
        rh_hi=m["radius"][2],
        MV=m["MV"][1][1],
        MV_lo=m["MV"][1][0],
        MV_hi=m["MV"][1][2],
        mode_mass=m["mass"],
        multimodal=multi,
        mode_evidence="Appendix " + cid,
        expected_members=float(clean),
        gaia_used=len(motion.get("used_ids", [])),
        gaia_log_factor=logb,
        gaia_tail=motiontail,
        foreground_stars=len(foreground),
        desi_targets=len(matches),
        secure_extragalactic=nh,
        independent_catalog=best[1],
        independent_tail=best[0],
        automatic_eligibility=stat,
        eligibility_reason=(
            "all stages on one branch"
            if stat == "pass"
            else "|".join(reasons) or "missing evidence"
        ),
        conclusion=assessment,
        ambiguity=ambiguity,
        next_measurement=(
            "Two-band sequence to 1.2 mag below turnoff"
            if multi or not ident
            else "Member velocities at multiple epochs"
        ),
        g5_target=extlim[0],
        r5_target=extlim[1],
        target_seeing_arcsec=seeing,
        expected_target_members=extlim[2],
        bright_r20p5=m["bright"][1],
    )
    bright_list = []
    if len(xy) > 1:
        sep = cKDTree(xy * 3600).query(xy * 3600, k=2)[0][:, 1]
        for j in np.argsort(-prob[pos]):
            if prob[pos, j] < 0.3:
                break
            if src[j, 1] < 20.5 and sep[j] > max(1.0, seeing * 1.5):
                bright_list.append(
                    dict(
                        native_id=st["source_id"][j].tolist(),
                        ra=float(st["ra_dec"][j, 0]),
                        dec=float(st["ra_dec"][j, 1]),
                        r0=float(src[j, 1]),
                        p=float(prob[pos, j]),
                        nearest_selected_arcsec=float(sep[j]),
                    )
                )
    ev = dict(
        bright_spectroscopy=bright_list,
        modes=modes,
        rv_tests=rvtests,
        gaia_sources=matched_stars,
        nodes=dm.tolist(),
        gr_mass=w0.tolist(),
        joint_mass=w.tolist(),
        phot=phot,
        foreground=foreground,
        native=maybe(out / "native" / (cid + ".json")),
        spec=matches,
        astrometry=motion,
        raw_aliases=g["aliases"],
        cut_failures=reasons,
        prior_members=float(initial),
        updated_members=float(clean),
        common_union=[obj["high_members_in_aperture"], obj["high_member_union"]],
        bounds=[min(b["radius_edge_mass"] for b in bg), float(w[0] + w[-1])],
        gr_log_evidence=[b["log_evidence_vs_field"] for b in bg],
        ebv=ebv,
    )
    return row, ev


def catalog_one(task):
    out, cid, group, binding = task
    rows, criteria, page, spec = _catalog_context
    row, ev = analyze(out, cid, group, rows, binding, criteria, page, spec)
    write_json(out / "objects" / (cid + ".json"), dict(row=row, evidence=ev))


def catalog_context(rows, criteria, page, spec):
    global _catalog_context
    _catalog_context = rows, criteria, page, spec


def main(out):
    g = read(out / "mapping.json")
    criteria = read(out / "criteria.json")
    spec = read(out / "spectra/targets.json")
    rows = {r["number"]: r for r in read_csv(MASTER)}
    page = {
        r["number"]: f"F{i:02}"
        for i, r in enumerate(read_csv(out / "final_pages.csv"), 1)
    }
    idx = {b["number"]: b for b in read(ARCHIVE / "branch_bindings.json")}
    for name in ("bindings.private.json", "screen.private.json"):
        idx.update((b["number"], b) for b in read(PAST / name))
    target = out / "objects"
    target.mkdir(exist_ok=True)
    from concurrent.futures import ProcessPoolExecutor
    import os

    tasks = [
        (out, cid, group, archive_binding(rows[group["anchor"]], idx))
        for cid, group in g.items()
        if (out / "fits" / (cid + ".json")).is_file()
        and (out / "motion" / (cid + ".json")).is_file()
    ]
    workers = min(3, int(os.getenv("SLURM_CPUS_PER_TASK", "1")))
    with ProcessPoolExecutor(
        workers, initializer=catalog_context, initargs=(rows, criteria, page, spec)
    ) as pool:
        list(pool.map(catalog_one, tasks))
    print(len(list(target.glob("*.json"))), flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
