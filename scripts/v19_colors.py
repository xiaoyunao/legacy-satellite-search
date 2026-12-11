"""Conditional i/z flux evidence with a gr-matched local colour distribution."""

import numpy as np
from scipy.special import logsumexp, expit
from scripts.v18_bands import observed, table, ARCHIVE


def update(m, probs, dms, region):
    if region == "north":
        return (
            np.zeros(len(dms)),
            probs,
            dict(status="no_validated_northern_extra_band_template"),
        )
    ids = [tuple(map(int, x)) for x in m["source_id"]]
    index = {k: i for i, k in enumerate(ids)}
    obs = list(observed(region, set(ids)))
    flux = np.full((len(ids), 2), np.nan)
    err = flux.copy()
    for key, q in obs:
        j = index[key]
        for k, b in enumerate("IZ"):
            if (
                "NOBS_" + b not in q.dtype.names
                or q["NOBS_" + b] <= 0
                or q["FLUX_IVAR_" + b] <= 0
                or q["MW_TRANSMISSION_" + b] <= 0
            ):
                continue
            f = q["FLUX_" + b] / q["MW_TRANSMISSION_" + b]
            e = (q["FLUX_IVAR_" + b] ** -0.5) / q["MW_TRANSMISSION_" + b]
            flux[j, k] = f
            err[j, k] = e
    gr = m["gr"]
    grerr = np.hypot(m["errors_gr"], 0.05)
    templates = []
    for name in ("des-12-00010.dat", "des-10-00010.dat", "des-12-00020.dat"):
        hdr, t = table(ARCHIVE / "templates" / name)
        phot = t[:, [hdr.index(k) for k in "griz"]]
        weights = np.maximum(0, np.gradient(t[:, hdr.index("int_IMF")]))
        templates.append((phot, weights / weights.sum() / 3))
    phot = np.concatenate([v[0] for v in templates])
    logimf = np.log(np.maximum(np.concatenate([v[1] for v in templates]), 1e-300))
    rest = probs.max(0) < 0.12
    corrections = np.zeros_like(probs)
    rr = 10 ** (0.4 * (22.5 - gr[:, 1]))
    normalized = flux / rr[:, None]
    count = 0
    for j in np.flatnonzero(probs.max(0) >= 0.12):
        bands = np.flatnonzero(np.isfinite(flux[j]) & np.isfinite(err[j]))
        if len(bands) == 0:
            continue
        eligible = np.flatnonzero(rest & np.isfinite(normalized[:, bands]).all(1))
        if len(eligible) < 12:
            continue
        delta = ((gr[eligible, 1] - gr[j, 1]) / 0.75) ** 2 + (
            (np.diff(gr[eligible], axis=1).ravel() - np.diff(gr[j]).item()) / 0.25
        ) ** 2
        near = eligible[np.argsort(delta)[: min(len(eligible), 48)]]
        if np.sort(delta)[min(11, len(delta) - 1)] > 9:
            continue
        x = flux[j, bands]
        centers = normalized[near][:, bands] * rr[j]
        width = np.maximum(
            np.subtract(*np.percentile(centers, [75, 25], axis=0)) / 1.349 * 0.55,
            0.06 * rr[j],
        )
        se = np.hypot(err[j, bands], width)
        fl = logsumexp(
            -0.5 * np.sum(((x - centers) / se) ** 2 + np.log(2 * np.pi * se**2), axis=1)
        ) - np.log(len(near))
        for i, dm in enumerate(dms):
            if probs[i, j] < 1e-5:
                continue
            base = logimf - 0.5 * np.sum(
                ((phot[:, :2] + dm - gr[j]) / grerr[j]) ** 2, axis=1
            )
            pred = 10 ** (0.4 * (22.5 - dm - phot[:, 2 + bands]))
            e = np.hypot(err[j, bands], 0.06 * pred)
            sl = logsumexp(
                base
                - 0.5
                * np.sum(((x - pred) / e) ** 2 + np.log(2 * np.pi * e * e), axis=1)
            ) - logsumexp(base)
            # Symmetric broad outlier component for model/field mismatch.
            corrections[i, j] = np.logaddexp(
                np.log(0.95) + sl, np.log(0.05) + fl
            ) - np.logaddexp(np.log(0.95) + fl, np.log(0.05) + sl)
        count += 1
    p = np.clip(probs, 1e-9, 1 - 1e-9)
    factor = np.logaddexp(np.log1p(-p), np.log(p) + corrections)
    return (
        factor.sum(1),
        np.exp(np.log(p) + corrections - factor),
        dict(status="conditional_measured", informative_sources=count),
    )
