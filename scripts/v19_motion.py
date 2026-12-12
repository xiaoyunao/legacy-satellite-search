"""Condition the spatial/CMD distance likelihood on individually matched Gaia data.

Gaia sampling is conditional on successful identification; missing counterparts
carry no astrometric factor. A photometric-marginal plug-in is explicitly used.
"""

from functools import lru_cache
from pathlib import Path
import hashlib, json, sys
import numpy as np
from scipy.special import logsumexp
from scipy.stats import multivariate_normal
from scripts import v18_external as ext
from scripts.v19_inventory import MASTER, PREV
from scripts.v18_objects import read, read_csv, write_json

EXTRA = (
    "PHOT_BP_MEAN_MAG",
    "PHOT_RP_MEAN_MAG",
    "PARALLAX_PMRA_CORR",
    "PARALLAX_PMDEC_CORR",
)
ext.KEYS = tuple(dict.fromkeys((*ext.KEYS, *EXTRA)))


def dataset(t):
    y = np.array([t[k] for k in ("PARALLAX", "PMRA", "PMDEC")]).T
    sig = np.array([t[k] for k in ("PARALLAX_ERROR", "PMRA_ERROR", "PMDEC_ERROR")]).T
    cov = np.array([np.diag(v * v) for v in sig])
    for i, j, k in (
        (0, 1, "PARALLAX_PMRA_CORR"),
        (0, 2, "PARALLAX_PMDEC_CORR"),
        (1, 2, "PMRA_PMDEC_CORR"),
    ):
        cov[:, i, j] = cov[:, j, i] = np.nan_to_num(t[k]) * sig[:, i] * sig[:, j]
    cov += np.diag([0.04**2, 0.08**2, 0.08**2])
    return y, cov


def lnorm(delta, cv):
    inv = np.linalg.inv(cv)
    return -0.5 * (
        delta.shape[-1] * np.log(2 * np.pi)
        + np.linalg.slogdet(cv)[1]
        + np.einsum("...i,ij,...j->...", delta, inv, delta)
    )


from ls_satsearch.counterparts import member_after_association


def calibrate(obs, field, pmem, dms, seed, trials=48):
    rng = np.random.default_rng(seed)
    oy, oc = dataset(obs)
    fy, fc = dataset(field)
    mags = field["PHOT_G_MEAN_MAG"]
    color = field["PHOT_BP_MEAN_MAG"] - field["PHOT_RP_MEAN_MAG"]
    pools = []
    for r in obs:
        diff = ((mags - r["PHOT_G_MEAN_MAG"]) / 0.5) ** 2
        col = r["PHOT_BP_MEAN_MAG"] - r["PHOT_RP_MEAN_MAG"]
        if np.isfinite(col) and np.isfinite(color).sum() > 20:
            diff += np.where(np.isfinite(color), ((color - col) / 0.5) ** 2, 9)
        pools.append(np.argsort(diff)[: min(80, len(diff))])

    def calc(y, cov, exclude=None):
        # Importance proposals centered on each measured PM and on a broad
        # isotropic prior. Include small astrometric systematics in the width.
        means = np.vstack([[0.0, 0.0], y[:, 1:]])
        cs = [np.eye(2) * 16.0, *[c[1:, 1:] for c in cov]]
        nodes = np.concatenate(
            [
                m + rng.normal(size=(96, 2)) @ np.linalg.cholesky(c).T
                for m, c in zip(means, cs)
            ]
        )
        logpdf = np.array([lnorm(nodes - m, c) for m, c in zip(means, cs)])
        lw = logpdf[0] - logsumexp(logpdf, axis=0) + np.log(len(cs))
        lw -= logsumexp(lw)
        logs = np.broadcast_to(lw, (len(dms), len(lw))).copy()
        # One latent parallax offset for all stars at a proposed systemic motion.
        # Balanced three-node quadrature moments within each Gaussian proposal.
        offsets = np.tile(
            np.repeat([-0.025 * np.sqrt(3.0), 0.0, 0.025 * np.sqrt(3.0)], [16, 64, 16]),
            len(cs),
        )
        ratios = []
        for i, (v, c, pool) in enumerate(zip(y, cov, pools)):
            if exclude is not None:
                pool = pool[pool != exclude[i]]
            # Empirical mixture in observed parallax and PM, regularized in sparse tails.
            bw = np.maximum(
                np.subtract(*np.percentile(fy[pool], [75, 25], axis=0)) / 1.349 * 0.52,
                [0.15, 0.5, 0.5],
            )
            residual = fy[pool] - v
            cc = fc[pool] + c + np.diag(bw * bw)
            lp = -0.5 * (
                3 * np.log(2 * np.pi)
                + np.linalg.slogdet(cc)[1]
                + np.einsum("ni,nij,nj->n", residual, np.linalg.inv(cc), residual)
            )
            field_log = np.logaddexp(
                np.log(0.98) + logsumexp(lp) - np.log(len(pool)),
                np.log(0.02) + lnorm(v, np.diag([4.0, 100.0, 100.0])),
            )
            par = 1 / (10 ** ((dms - 10) / 5)) - 0.017
            delta = np.empty((len(dms), len(lw), 3))
            delta[:, :, 0] = (v[0] - par)[:, None] - offsets
            delta[:, :, 1:] = v[1:] - nodes
            logr = lnorm(delta, c) - field_log
            prior = np.clip(pmem[:, i, None], 0.00001, 0.99999)
            term = np.logaddexp(np.log1p(-prior), np.log(prior) + logr)
            logs += term
            ratios.append(np.exp(np.log(prior) + logr - term))
        logbf = logsumexp(logs, axis=1)
        norm = np.exp(logs - logbf[:, None])
        posterior = np.column_stack([(a * norm).sum(axis=1) for a in ratios])
        mu = norm @ nodes
        centered = nodes[None, :, :] - mu[:, None, :]
        cov = (
            np.einsum("dn,dni,dnj->dij", norm, centered, centered) + np.eye(2) * 0.04**2
        )
        return logbf, posterior, mu, cov

    val, p, mu, m_cov = calc(oy, oc)
    null = []
    for _ in range(trials):
        chosen = []
        for pool in pools:
            available = np.setdiff1d(pool, chosen)
            if not len(available):
                break
            chosen.append(rng.choice(available))
        if len(chosen) == len(obs):
            null.append(float(calc(fy[chosen], fc[chosen], chosen)[0].max()))
    return val, p, mu, m_cov, null


def run(out, cid, g, spec):
    p = out / "motion" / (cid + ".json")
    if p.exists() and read(p).get("calibration_version") == 3:
        return
    f = out / "stars" / (cid + ".npz")
    if not f.exists():
        return
    with np.load(f) as a:
        m = {k: a[k] for k in a.files}
    dms = m["distance_nodes"]
    probs = m["membership_by_dm"].astype(float)
    from scripts.v19_colors import update

    band_factor, probs, band_info = update(m, probs, dms, g["region"])
    idx = {tuple(k): i for i, k in enumerate(m["source_id"])}
    # Spectral exclusions use only secure extragalactic Redrock fits.
    bad = set()
    for t in spec:
        if (
            t.get("ZWARN") == 0
            and t.get("DELTACHI2", 0) > 25
            and t.get("SPECTYPE") in ("QSO", "GALAXY")
            and t.get("Z", 0) > 0.003
        ):
            bad.update(
                tuple(q["contributor"])
                for q in t["matches"]
                if q["alias"] in g["aliases"] and tuple(q["contributor"]) in idx
            )
    spectral = sum(
        (np.log1p(-np.minimum(probs[:, idx[k]], 0.99999)) for k in bad),
        start=np.zeros(len(dms)),
    )
    # Include sources eligible in any plausible mode on the common selected catalogue.
    m["probability"] = probs.max(axis=0)
    row = {
        "ra_deg": g["ra"],
        "dec_deg": g["dec"],
        "dm": float(np.median(dms)),
        "number": cid,
    }
    _, matches = ext.gaia_check(row, m)
    sky, _ = ext.cone(g["ra"], g["dec"], 0.20)
    dist = (
        np.hypot(
            (sky["RA"] - g["ra"] + 180) % 360 - 180,
            (sky["DEC"] - g["dec"]) / np.cos(np.deg2rad(g["dec"])),
        )
        * 60
        * np.cos(np.deg2rad(g["dec"]))
    )
    field = sky[ext.quality(sky) & (dist > 5)]
    gi = {int(s["SOURCE_ID"]): j for j, s in enumerate(sky)}
    use = [r for r in matches if r["quality"] and tuple(r["contributor"]) not in bad]
    result = dict(
        calibration_version=3,
        nodes=list(dms),
        colour_log_factor=band_factor.tolist(),
        colour=band_info,
        spectral_log_factor=spectral.tolist(),
        excluded_ids=list(map(list, bad)),
        n_field=len(field),
        n_match=len(matches),
        matches=matches,
        astrometric_log_factor=[0.0] * len(dms),
    )
    if use and len(field) >= 20:
        ix = [idx[tuple(r["contributor"])] for r in use]
        # Downweight uncertain position matches relative to the adopted association radius.
        assoc = np.exp(
            -0.5 * (np.array([r["separation_arcsec"] for r in use]) / 0.45) ** 2
        )
        ls = probs[:, ix] * assoc
        obs = sky[[gi[r["SOURCE_ID"]] for r in use]]
        seed = int.from_bytes(hashlib.sha256(cid.encode()).digest()[:4], "big")
        val, post, mu, m_cov, null = calibrate(obs, field, ls, dms, seed)
        result.update(
            used_ids=[r["contributor"] for r in use],
            astrometric_log_factor=val.tolist(),
            posterior=member_after_association(probs[:, ix], assoc, post).tolist(),
            association_weight=assoc.tolist(),
            counterpart_member_posterior=post.tolist(),
            prior=ls.tolist(),
            mean_pm=mu.tolist(),
            pm_covariance=m_cov.tolist(),
            n_controls=len(null),
            exceed=sum(x >= val.max() for x in null),
            control_max=null,
        )
    np.savez_compressed(
        out / "motion" / (cid + ".npz"),
        source_id=m["source_id"],
        p_after_colours=probs.astype("f4"),
    )
    write_json(p, result)


def main(out):
    (out / "motion").mkdir(exist_ok=True)
    g = read(out / "mapping.json")
    rows = {r["number"]: r for r in read_csv(MASTER)}
    for f in (out / "fits").glob("control-*.json"):
        n = f.stem[8:]
        r = rows[n]
        g[f.stem] = dict(ra=float(r["ra_deg"]), dec=float(r["dec_deg"]), aliases=[n])
    for group in g.values():
        group["region"] = (
            "north" if "north" in rows[group["aliases"][0]]["detections"] else "south"
        )
    spec = read(out / "spectra/targets.json")
    from concurrent.futures import ProcessPoolExecutor

    tasks = [
        (out, cid, v, spec)
        for cid, v in g.items()
        if (out / "fits" / (cid + ".json")).is_file()
        and (
            not (out / "motion" / (cid + ".json")).exists()
            or read(out / "motion" / (cid + ".json")).get("calibration_version") != 3
        )
    ]
    with ProcessPoolExecutor(4) as pool:
        for cid, status in pool.map(worker, tasks):
            print(cid, status, flush=True)


def worker(task):
    try:
        run(*task)
        return task[1], "measured"
    except Exception as exc:
        return task[1], repr(exc)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
