"""Calibrate independent CADC cutouts against field stars and test point-source recovery."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import hashlib, sys
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_scales
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from scripts.v18_objects import read, write_json


def load_image(file, ra, dec):
    candidates = []
    with fits.open(file, memmap=False) as hdus:
        for h in hdus:
            if h.header.get("NAXIS") != 2 or h.header.get("EXTNAME", "SCI").upper() in (
                "ERR",
                "DQ",
                "WHT",
                "WEIGHT",
                "MASK",
                "VAR",
            ):
                continue
            w = WCS(h.header).celestial
            if not w.has_celestial:
                continue
            x, y = w.all_world2pix(ra, dec, 0)
            if not np.isfinite(x + y):
                continue
            ny, nx = h.data.shape
            margin = min(float(x), float(y), nx - float(x) - 1, ny - float(y) - 1)
            if margin >= 0:
                candidates.append((margin, np.array(h.data, dtype=float), w))
    if not candidates:
        raise ValueError("no science HDU contains center")
    _, img, w = max(candidates, key=lambda q: q[0])
    return img, w


def mesh(img):
    ny, nx = img.shape
    b = 48
    ys = np.arange(0, ny, b)
    xs = np.arange(0, nx, b)
    med = np.zeros((len(ys), len(xs)))
    mad = med.copy()
    for j, y in enumerate(ys):
        for i, x in enumerate(xs):
            a = img[y : y + b, x : x + b]
            v = a[np.isfinite(a) & (a != 0)]
            if len(v) > 20:
                med[j, i] = np.median(v)
                mad[j, i] = 1.4826 * np.median(abs(v - med[j, i]))
    if not (mad > 0).any():
        raise ValueError("no measurable sky noise")
    mad[mad <= 0] = np.median(mad[mad > 0])
    coords = (np.indices(img.shape) - b / 2) / b
    return tuple(
        ndi.map_coordinates(a, coords, order=1, mode="nearest") for a in (med, mad)
    )


def kernel(sig):
    n = int(np.ceil(4 * sig))
    y, x = np.mgrid[-n : n + 1, -n : n + 1]
    a = np.exp(-0.5 * (x * x + y * y) / sig**2)
    return a / a.sum()


def detect(sky, noise, good, sig):
    from scipy.signal import fftconvolve

    k = kernel(sig)
    norm = np.sum(k * k)
    flux = fftconvolve(sky, k, mode="same") / norm
    err = np.sqrt(np.maximum(fftconvolve(noise**2, k * k, mode="same"), 1e-10)) / norm
    significance = flux / err
    # Measure the actual filtered noise, including correlations in resampled coadds.
    samples = significance[good]
    scale = max(1.0, 1.4826 * np.median(abs(samples - np.median(samples))))
    err *= scale
    sn = flux / err
    good = ndi.binary_erosion(good, iterations=int(np.ceil(3 * sig)))
    y, x = np.where(
        good & (sn >= 5) & (sn == ndi.maximum_filter(sn, size=max(3, 2 * int(sig) + 1)))
    )
    return np.column_stack((x, y)), flux[y, x], err[y, x], flux, err, good


def measure(file, g, m, b, meta, fallback_fwhm=None):
    img, w = load_image(file, g["ra"], g["dec"])
    ps = np.mean(proj_plane_pixel_scales(w)) * 3600
    if not 0.015 < ps < 2.0:
        raise ValueError("invalid pixel scale")
    bg, noise = mesh(img)
    good = np.isfinite(img) & (img != 0)
    sky = np.where(good, img - bg, 0.0)
    x, y = w.all_world2pix(*m["ra_dec"].T, 0)
    radii = []
    for j in np.argsort(m["gr"][:, b]):
        if not 16.2 < m["gr"][j, b] < 21 or not np.isfinite(x[j] + y[j]):
            continue
        xx, yy = int(round(x[j])), int(round(y[j]))
        r = min(12, max(4, round(1.8 / ps)))
        if xx < r or yy < r or xx + r >= img.shape[1] or yy + r >= img.shape[0]:
            continue
        a = sky[yy - r : yy + r + 1, xx - r : xx + r + 1]
        yg, xg = np.mgrid[-r : r + 1, -r : r + 1]
        a = np.maximum(a, 0) * (xg * xg + yg * yg < r * r)
        if a.sum() <= 0 or a.max() < 10 * noise[yy, xx]:
            continue
        dx, dy = (a * xg).sum() / a.sum(), (a * yg).sum() / a.sum()
        if np.hypot(dx, dy) > 1.0 / ps:
            continue
        rad = np.hypot(xg - dx, yg - dy)
        o = np.argsort(rad.ravel())
        radius = np.interp(0.5, np.cumsum(a.ravel()[o]) / a.sum(), rad.ravel()[o])
        radii.append(radius)
    if len(radii) >= 3:
        sig = np.clip(np.median(radii) / 1.1774, 0.7, 6.0)
    elif fallback_fwhm and 0.35 < fallback_fwhm < 4:
        sig = fallback_fwhm / (2.355 * ps)
    else:
        raise ValueError("too few bright PSF references")
    xy, flux, err, fmap, emap, ok = detect(sky, noise, good, sig)
    if len(xy) < 5:
        raise ValueError("too few detections")
    pts = np.column_stack((x, y))
    inside = np.isfinite(pts).all(1)
    idx = np.flatnonzero(inside)
    dist, match = cKDTree(xy).query(pts[idx])
    take = dist * ps < max(0.5, min(0.85, 1.4 * sig * ps))
    idx, match = idx[take], match[take]
    # Require unique sky associations in zero-point and colour calibration.
    un, ct = np.unique(match, return_counts=True)
    take = np.isin(match, un[ct == 1])
    idx, match = idx[take], match[take]
    take = (
        (flux[match] / err[match] >= 10)
        & (m["gr"][idx, b] > 16.2)
        & (m["gr"][idx, b] < 22.2)
        & (m["membership_by_dm"].max(0)[idx] < 0.25)
    )
    ii, jj = idx[take], match[take]
    if len(ii) < 4:
        raise ValueError("fewer than four isolated field calibrators")
    col = m["gr"][ii, 0] - m["gr"][ii, 1]
    dif = m["gr"][ii, b] + 2.5 * np.log10(flux[jj])
    pivot = np.median(col)
    X = np.column_stack((np.ones(len(ii)), col - pivot))
    vary = len(ii) >= 9 and np.ptp(col) > 0.6
    keep = np.ones(len(ii), bool)
    for _ in range(3):
        if keep.sum() < 4:
            raise ValueError("unstable photometric calibration")
        coef = (
            np.linalg.lstsq(X[keep], dif[keep], rcond=None)[0]
            if vary
            else [np.median(dif[keep]), 0.0]
        )
        resid = dif - X @ coef
        scatter = max(
            0.035, 1.4826 * np.median(abs(resid[keep] - np.median(resid[keep])))
        )
        keep = abs(resid) < 3 * scatter
    if scatter > 0.25:
        raise ValueError("field calibration scatter exceeds 0.25 mag")
    zp, slope = coef
    # Artificial stars enter the native cutout before filtering. Blank locations and
    # sign-reversed detections quantify chance coincidences and symmetric noise peaks.
    rng = np.random.default_rng(1098)
    iy, ix = np.where(ok)
    pairs = np.column_stack([ix, iy])
    positions = pairs[rng.choice(len(pairs), min(900, len(pairs)), replace=False)]
    # Test on random usable sky; an existing peak cannot count as a recovery.
    alone = cKDTree(xy).query(positions)[0] > 3 * sig
    positions = positions[alone]
    results = []
    k = kernel(sig)
    rr = k.shape[0] // 2
    for snr in (4.0, 6.0, 10.0):
        sim = sky.copy()
        spots = []
        for x0, y0 in positions:
            if len(spots) >= 36:
                break
            if x0 < rr or y0 < rr or x0 + rr >= img.shape[1] or y0 + rr >= img.shape[0]:
                continue
            if any(np.hypot(x0 - u, y0 - v) < 8 * sig for u, v in spots):
                continue
            sim[y0 - rr : y0 + rr + 1, x0 - rr : x0 + rr + 1] += k * snr * emap[y0, x0]
            spots.append((x0, y0))
        pts2, *_ = detect(sim, noise, good, sig)
        hits = (
            sum(cKDTree(pts2).query(spots)[0] < max(2, 1.4 * sig))
            if len(pts2) and spots
            else 0
        )
        results.append([snr, int(hits), len(spots)])
    neg = detect(-sky, noise, good, sig)[0]
    radecs = np.array(w.all_pix2world(xy[:, 0], xy[:, 1], 0)).T
    return dict(
        filter=meta,
        seeing_arcsec=float(2.355 * sig * ps),
        pixel_arcsec=float(ps),
        calibrators=int(keep.sum()),
        zero=float(zp),
        slope=float(slope),
        pivot=float(pivot),
        scatter=float(scatter),
        depth5_dereddened=float(zp - 2.5 * np.log10(5 * np.median(emap[ok]))),
        injections=results,
        negative_peaks=len(neg),
        n_sources=len(xy),
    ), dict(
        sky=radecs,
        mag0=zp - 2.5 * np.log10(flux),
        err=np.hypot(scatter, 1.08574 * err / flux),
        valid=ok[::8, ::8],
        wcs=w.to_header().tostring(),
    )


def one(task):
    out, cid, g = task
    result = out / "native" / (cid + ".json")
    newest = max(
        (f.stat().st_mtime for f in (out / "pixels" / cid).glob("*.json")), default=0
    )
    if result.is_file() and result.stat().st_mtime >= newest:
        return
    folder = out / "pixels" / cid
    mpath = out / "stars" / (cid + ".npz")
    if not mpath.exists() or not (folder / "cadcr.json").exists():
        return
    with np.load(mpath) as m:
        summary = {}
        for j, (b, arm) in enumerate((("g", "cadc"), ("r", "cadcr"))):
            receipt = folder / (arm + ".json")
            if not receipt.exists():
                continue
            data = read(receipt)
            exact = folder / (arm + "-exact.json")
            if exact.exists() and read(exact)["products"]:
                data = read(exact)
            if (
                not data["products"]
                and cid == "DR11-C049"
                and (folder / "smss.json").is_file()
            ):
                rec = read(folder / "smss.json").get(b)
                if rec:
                    try:
                        meta = next(
                            (
                                r
                                for r in read(folder / "smss.json")["metadata"]
                                if rec["url"] in (r.get("get_fits"), r.get("get_image"))
                            ),
                            {},
                        )
                        measured, arrays = measure(
                            folder / rec["name"],
                            g,
                            m,
                            j,
                            b,
                            float(meta.get("mean_fwhm") or 0),
                        )
                        summary[b] = dict(
                            status="measured",
                            collection="SkyMapper DR4",
                            sha256=rec["sha256"],
                            **measured,
                        )
                        np.savez_compressed(
                            out / "native" / (cid + "-" + b + ".npz"), **arrays
                        )
                    except (ValueError, IndexError, OSError) as exc:
                        summary[b] = dict(
                            status="insufficient_calibration",
                            collection="SkyMapper DR4",
                            reason=str(exc),
                        )
                    continue
            if not data["products"]:
                summary[b] = dict(status="no_cutout", errors=data["errors"])
                continue
            image = data["products"][0]
            fn = folder / image["name"]
            key = int(fn.name.split("-")[2].split(".")[0])
            meta = data["metadata"][key]
            filt = str(meta["energy_bandpassName"]).lower()
            if not (
                filt.startswith(b + ".")
                or filt.startswith(b + "_")
                or filt == b
                or filt.startswith("hsc-" + b)
                or ("-" + b + "-" in filt)
            ):
                summary[b] = dict(
                    status="non_equivalent_passband",
                    filter=filt,
                    collection=meta["collection"],
                )
                continue
            try:
                rec, arrays = measure(fn, g, m, j, filt)
                summary[b] = dict(
                    status="measured",
                    collection=meta["collection"],
                    sha256=image["sha256"],
                    **rec,
                )
                np.savez_compressed(out / "native" / (cid + "-" + b + ".npz"), **arrays)
            except (OSError, ValueError, IndexError) as e:
                summary[b] = dict(status="insufficient_calibration", reason=str(e))
    write_json(result, summary)


def main(out):
    (out / "native").mkdir(exist_ok=True)
    with ProcessPoolExecutor(2) as pool:
        list(
            pool.map(one, [(out, k, g) for k, g in read(out / "mapping.json").items()])
        )


if __name__ == "__main__":
    main(Path(sys.argv[1]))
