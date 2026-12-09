"""Member-level gr image/model checks and gr-predicted z flux on NERSC only."""

import os
from functools import lru_cache
from pathlib import Path
import fitsio
import numpy as np
from astropy.wcs import WCS
from scipy.special import logsumexp
from ls_satsearch.run import write_json
from scripts.v14_post_photometry import DIAGNOSTIC_NUMBERS
from scripts.v14_post_review import DATA, OUT, read
from scripts.v14_tan_native import WCS_KEYS

ROOT = Path(os.environ["LS_DR11_ROOT"])


@lru_cache(maxsize=2)
def bricknames(region):
    q = fitsio.read(
        ROOT / region / f"survey-bricks-dr11-{region}.fits.gz",
        ext=1,
        columns=["brickid", "brickname"],
        lower=True,
    )
    return {int(i): n.strip() for i, n in zip(q["brickid"], q["brickname"])}


def stamp(path, ra, dec):
    if not path.exists():
        return None
    with fitsio.FITS(path) as hd:
        ext = hd[1]
        w = WCS({k: v for k, v in dict(ext.read_header()).items() if k.startswith(WCS_KEYS)}, naxis=2)
        x, y = np.rint(w.world_to_pixel_values(ra, dec)).astype(int)
        h, b = ext.get_dims()
        if x < 7 or y < 7 or x + 7 >= b or y + 7 >= h:
            return None
        return ext[y - 7 : y + 8, x - 7 : x + 8].astype(float)


def model_z(template, dm, row):
    with template.open() as f:
        header = next(
            (
                line[1:].split()
                for line in f
                if line.startswith("#") and "int_IMF" in line and "M_ini" in line
            ),
            [],
        )
    if not all(k in header for k in ("g", "r", "z", "int_IMF")):
        return None
    g, r, z, imf = np.loadtxt(
        template, usecols=[header.index(k) for k in ("g", "r", "z", "int_IMF")], unpack=True
    )
    weight = np.maximum(0, np.gradient(imf))
    logp = np.log(np.maximum(weight, 1e-300))
    for band, mag in [("g", g), ("r", r)]:
        flux = row["flux_" + band]
        t = row["mw_transmission_" + band]
        iv = row["flux_ivar_" + band]
        if min(flux, iv, t) <= 0:
            return None
        m = 22.5 - 2.5 * np.log10(flux / t)
        err = np.hypot(1.08574 / (flux * np.sqrt(iv)), 0.045)
        logp -= 0.5 * ((mag + dm - m) / err) ** 2
    pred = 10 ** ((22.5 - z - dm) / 2.5) * row["mw_transmission_z"]
    p = np.exp(logp - logsumexp(logp))
    mean = np.dot(p, pred)
    if row["nobs_z"] <= 0 or row["flux_ivar_z"] <= 0:
        return dict(status="no_weighted_z_measurement")
    var = np.dot(p, (pred - mean) ** 2) + 1 / row["flux_ivar_z"] + (0.05 * mean) ** 2
    return dict(
        status="measured",
        flux=float(row["flux_z"]),
        expected=float(mean),
        pull=float((row["flux_z"] - mean) / np.sqrt(var)),
    )


def measure(row, with_z=False, *, directory=None, cumulative=False):
    num = row["number"]
    dst = (directory or OUT) / ("z" if with_z else "images") / (num + ".json")
    if dst.exists():
        return
    scan = read(row["scan"])
    reg = scan["config"].get("region", "south")
    template = DATA / "resources" / scan["config"]["isochrone"]
    with np.load(row["member"]) as ar:
        order = np.argsort(ar["probability"])[::-1]
        contribution = -np.log1p(-np.clip(ar["probability"][order], 0, 1-1e-14))
        count = (max(3, int(np.sum(ar["probability"] > .5)),
                     1 + int(np.searchsorted(np.cumsum(contribution), .9 * contribution.sum())))
                 if cumulative else (12 if with_z else 3))
        idx = order[:count]
        fraction = contribution[:count].sum() / max(contribution.sum(), 1e-15)
        ids = ar["source_ids"][idx]
        prob = ar["probability"][idx]
    q = []
    for brickid in sorted(set(int(i[1]) for i in ids)):
        b = bricknames(reg)[brickid]
        pre = ROOT / reg / "coadd" / b[:3] / b / f"legacysurvey-{b}"
        t = ROOT / reg / "tractor" / b[:3] / f"tractor-{b}.fits"
        if not t.exists():
            continue
        columns = ["release", "brickid", "objid", "ra", "dec"]
        if cumulative:
            columns += ["fracflux_g", "fracflux_r", "fracmasked_g", "fracmasked_r", "maskbits"]
        if with_z:
            columns += [
                p + "_" + k for p in ("flux", "flux_ivar", "mw_transmission", "nobs") for k in "grz"
            ]
        with fitsio.FITS(t) as hd:
            a = hd[1].read(columns=["objid"], lower=True)["objid"]
            mapping = {int(v): j for j, v in enumerate(a)}
            lookup = {
                int(i[2]): (int(i[0]), float(p)) for i, p in zip(ids, prob) if int(i[1]) == brickid
            }
            indices = sorted(mapping[i] for i in lookup if i in mapping)
            if not indices:
                continue
            stars = hd[1].read(rows=indices, columns=columns, lower=True)
        for star in stars:
            oid = int(star["objid"])
            rel, p = lookup[oid]
            if int(star["release"]) != rel or int(star["brickid"]) != brickid:
                continue
            vals = dict(id=[rel, brickid, oid], p=p)
            if cumulative:
                vals["quality"] = {k: float(star[k]) for k in columns if k.startswith(("frac", "mask"))}
            if with_z:
                vals["z"] = (
                    model_z(template, float(row["mode"]["fit_dm"]), star) if reg == "south" else None
                )
            else:
                for band in "gr":
                    data, mod, iv = [
                        stamp(Path(f"{pre}-{tag}-{band}.fits.fz"), star["ra"], star["dec"])
                        for tag in ("image", "model", "invvar")
                    ]
                    if any(v is None for v in (data, mod, iv)):
                        continue
                    if cumulative:
                        np.savez_compressed(dst.parent / f"{num}-{brickid}-{oid}-{band}.npz",
                                            image=data, model=mod, residual=data-mod, inverse_variance=iv)
                    y, x = np.ogrid[-7:8, -7:8]
                    on = (x * x + y * y <= 16) & (iv > 0) & np.isfinite(data + mod + iv)
                    if on.sum() < 12:
                        continue
                    obs = float(data[on].sum())
                    modeled = float(mod[on].sum())
                    vals[band] = dict(
                        pixels=int(on.sum()),
                        positive_flux=obs > 0,
                        model_flux=modeled,
                        fractional_abs_residual=float(
                            abs((data - mod)[on].sum()) / max(abs(modeled), 1e-6)
                        ),
                        rms_residual_noise=float(np.sqrt(np.mean((data - mod)[on] ** 2 * iv[on]))),
                    )
            q.append(vals)
    write_json(dst, dict(number=num, requested=len(ids), fraction=float(fraction), bound=len(q), sources=q))


if __name__ == "__main__":
    import sys
    from functools import partial
    from concurrent.futures import ProcessPoolExecutor

    z = sys.argv[1] == "z"
    rows = read(OUT / "bindings.private.json")
    if (OUT / "screen.private.json").exists():
        rows += read(OUT / "screen.private.json")
    use = (
        set(read(OUT / "deep_plan.private.json"))
        if z
        else {
            r["number"]
            for r in rows
            if r["assessment"] == "1"
            or r["control"]
            or r["number"] in DIAGNOSTIC_NUMBERS
            or r["batch"] == "screen"
        }
    )
    (OUT / ("z" if z else "images")).mkdir(exist_ok=True)
    with ProcessPoolExecutor(2) as pool:
        for _ in pool.map(partial(measure, with_z=z), [r for r in rows if r["number"] in use]):
            pass
