"""Independent CMD excesses with native support and matched-aperture comparisons."""

from pathlib import Path
from functools import lru_cache
import sys, json, gzip, csv
import numpy as np
import fitsio
from astropy.io import fits
from astropy.wcs import WCS
from scipy.spatial import cKDTree
from scipy.stats import binom
from scripts.v18_objects import DATA, ARCHIVE, read, read_csv, write_json
from scripts.v19_inventory import MASTER
from scripts.v18_inference import table

SDROOT = Path("/global/cfs/cdirs/cosmo/data/sdss/dr12/boss")


@lru_cache(1)
def fields():
    keys = "RA DEC RUN RERUN CAMCOL FIELD NODE INCL MU_START MU_END NU_START NU_END SCORE PSF_FWHM".split()
    f = fitsio.read(
        str(next((SDROOT / "resolve").glob("*/window_flist.fits"))), columns=keys
    )
    return f[f["SCORE"] > 0.6]


def sd_near(ra, dec):
    f = fields()
    return f[
        (abs(f["DEC"] - dec) < 0.6)
        & (abs((f["RA"] - ra + 180) % 360 - 180) * np.cos(np.deg2rad(dec)) < 0.6)
    ]


def sdmask(ra, dec, fs):
    good = np.zeros(ra.shape, bool)
    for f in fs:
        node, inc = np.deg2rad([f["NODE"], f["INCL"]])
        lon = np.deg2rad(ra) - node
        lat = np.deg2rad(dec)
        x = np.cos(lat) * np.cos(lon)
        y = np.cos(lat) * np.sin(lon)
        z = np.sin(lat)
        mu = np.rad2deg(np.arctan2(y * np.cos(inc) + z * np.sin(inc), x) + node) % 360
        nu = np.rad2deg(np.arcsin(np.clip(z * np.cos(inc) - y * np.sin(inc), -1, 1)))
        good |= (
            (((mu - f["MU_START"]) % 360) < ((f["MU_END"] - f["MU_START"]) % 360))
            & (nu >= f["NU_START"])
            & (nu <= f["NU_END"])
        )
    return good


def sdlocal(fs, ra, dec):
    data = []
    for f in fs:
        run = int(f["RUN"])
        cam = int(f["CAMCOL"])
        field = int(f["FIELD"])
        p = (
            SDROOT
            / "photoObj"
            / str(f["RERUN"]).strip()
            / str(run)
            / str(cam)
            / f"photoObj-{run:06}-{cam}-{field:04}.fits"
        )
        if not p.exists():
            continue
        a = fitsio.read(
            str(p),
            columns="RA DEC RESOLVE_STATUS OBJC_TYPE FLAGS FLAGS2 PSFFLUX PSFFLUX_IVAR EXTINCTION".split(),
        )
        ok = (
            (a["OBJC_TYPE"] == 6)
            & ((a["RESOLVE_STATUS"] & 256) > 0)
            & (a["PSFFLUX"][:, 1:3] > 0).all(1)
            & (a["PSFFLUX_IVAR"][:, 1:3] > 0).all(1)
        )
        from ls_satsearch.counterparts import sdss_stellar_clean
        with np.errstate(invalid="ignore", divide="ignore"):
            error = 1.085736 / (a["PSFFLUX"][:, 1:3] * np.sqrt(a["PSFFLUX_IVAR"][:, 1:3]))
        ok &= sdss_stellar_clean(a["FLAGS"][:, 1:3], a["FLAGS2"][:, 1:3], error).all(1)
        a = a[ok]
        mag = 22.5 - 2.5 * np.log10(a["PSFFLUX"][:, 1:3]) - a["EXTINCTION"][:, 1:3]
        err = 1.08574 / (a["PSFFLUX"][:, 1:3] * np.sqrt(a["PSFFLUX_IVAR"][:, 1:3]))
        data.extend(np.column_stack([a["RA"], a["DEC"], mag, err]))
    return np.array(data).reshape(-1, 6)


def support(filelist, ra, dec):
    valid = np.ones(ra.shape, bool)
    for f in filelist:
        with fits.open(f, memmap=False) as h:
            im = next(x for x in h if x.header.get("NAXIS") == 2)
            x, y = WCS(im.header).celestial.all_world2pix(ra, dec, 0)
            x = np.rint(x).astype(int)
            y = np.rint(y).astype(int)
            ok = (x >= 0) & (y >= 0) & (x < im.data.shape[1]) & (y < im.data.shape[0])
            z = im.data[
                np.clip(y, 0, im.data.shape[0] - 1), np.clip(x, 0, im.data.shape[1] - 1)
            ]
            valid &= (
                ok
                & np.isfinite(z)
                & ((z == 0) if "mask" in f.name or "native" in f.name else (z > 0))
            )
    return valid


@lru_cache(maxsize=256)
def extinction(out, cid, region):
    from scripts import v18_bands as bands

    bands.COLS = tuple(dict.fromkeys((*bands.COLS, "EBV")))
    with np.load(out / "stars" / (cid + ".npz")) as a:
        ids = set(map(tuple, a["source_id"]))
    values = [
        float(q["EBV"])
        for _, q in bands.observed(region, ids)
        if "EBV" in q.dtype.names and np.isfinite(q["EBV"])
    ]
    return float(np.median(values)) if values else None


def measure(out, cid, g, r, arm):
    paths = [
        out / p / (cid + "-" + arm + ".json.gz") for p in ("transfer2", "transfer")
    ]
    f = next((p for p in paths if p.exists()), None)
    raw = json.load(gzip.open(f, "rt")) if f else []
    ra, dec = g["ra"], g["dec"]
    fs = sd_near(ra, dec) if arm == "sdss" else []
    eb = json.loads(r["conditions_core_off_matched"] or "{}").get("EBV", [None])[0]
    if eb is None:
        old = json.loads(r["independent_PS1_DR2_CMD"] or "{}")
        eb = old.get("reddening_ebv")
    if eb is None:
        eb = extinction(out, cid, "north" if "north" in r["detections"] else "south")
    if arm == "ps1":
        keys = "raStack decStack gPSFMag rPSFMag gPSFMagErr rPSFMagErr iPSFMag iKronMag".split()
    elif arm == "cadc":
        keys = []
    elif arm == "sdss":
        keys = "ra dec g0 r0 psfMagErr_g psfMagErr_r".split()
    else:
        keys = "ra dec mag_psf_g mag_psf_r magerr_psf_g magerr_psf_r extended_class_g".split()
    if arm == "cadc":
        from astropy.coordinates import SkyCoord
        from astropy import units as u

        arrays = []
        meta = read(out / "native" / (cid + ".json"))
        if not all(meta.get(b, {}).get("status") == "measured" for b in "gr"):
            return dict(status="no_calibrated_native_pair")
        for b in "gr":
            with np.load(out / "native" / (cid + "-" + b + ".npz")) as cache:
                arrays.append(dict(cache))
        a, b = arrays
        sg, sr = [SkyCoord(q["sky"][:, 0], q["sky"][:, 1], unit="deg") for q in arrays]
        ri, sep, _ = sg.match_to_catalog_sky(sr)
        gi = sr.match_to_catalog_sky(sg)[0]
        ok = (sep.arcsec < 0.85) & (gi[ri] == np.arange(len(sg)))
        j = ri[ok]
        ag, ar = meta["g"]["slope"], meta["r"]["slope"]
        if abs(1 - ag + ar) < 0.4:
            return dict(status="singular_colour_calibration")
        colour = (
            a["mag0"][ok]
            - b["mag0"][j]
            - ag * meta["g"]["pivot"]
            + ar * meta["r"]["pivot"]
        ) / (1 - ag + ar)
        mg = a["mag0"][ok] + ag * (colour - meta["g"]["pivot"])
        mr = b["mag0"][j] + ar * (colour - meta["r"]["pivot"])
        data = np.column_stack([a["sky"][ok], mg, mr, a["err"][ok], b["err"][j]])
    elif raw:
        data = np.array([[float(q[k] or "nan") for k in keys] for q in raw])
    elif arm == "sdss" and len(fs):
        data = sdlocal(fs, ra, dec)
    else:
        return dict(status="no_returned_sources", record_count=0)
    if not len(data):
        return dict(status="empty_catalogue")
    good = (
        (data[:, 2:4] > 10).all(1)
        & (data[:, 2:4] < 30).all(1)
        & (data[:, 4:6] > 0).all(1)
        & (data[:, 4:6] < 0.22).all(1)
    )
    if arm == "ps1":
        good &= (data[:, 6] > 10) & (data[:, 7] > 10) & (data[:, 6] - data[:, 7] < 0.05)
    if arm == "delve":
        good &= (data[:, 6] >= 0) & (data[:, 6] <= 1)
    a = data[good, :6].copy()
    if arm in ("delve", "ps1"):
        if eb is None:
            return dict(status="missing_extinction")
        a[:, 2:4] -= float(eb) * np.array(
            [3.172, 2.271] if arm == "ps1" else [3.186, 2.140]
        )
    px = 0.075
    axis = np.arange(-9, 9, px)
    gx, gy = np.meshgrid(axis, axis)
    cs = np.cos(np.deg2rad(dec))
    pra = (ra + gx / 60 / cs) % 360
    pdec = dec + gy / 60
    x = ((a[:, 0] - ra + 180) % 360 - 180) * 60 * cs
    y = (a[:, 1] - dec) * 60
    mfiles = list((out / "pixels" / cid).glob(arm + "-*-mask.fits.gz")) + list(
        (out / "pixels" / cid).glob(
            arm + "-*-wt.fits.gz" if arm == "ps1" else arm + "-*-weight.fits.gz"
        )
    )
    if arm == "ps1":
        direct = list((out / "pixels" / cid).glob("ps1-*-native.fits"))
        if len(direct) == 2:
            weight = [f for f in mfiles if "wt" in f.name]
            wide = list((out / "pixels" / cid).glob("ps1-*-widewt.fits.gz"))
            mfiles = direct + (wide if len(wide) == 2 else weight)
        else:
            return dict(status="native_bitmap_unavailable", usable_sources=len(a))
    if arm == "cadc":
        mask = np.ones(gx.shape, bool)
        for q in arrays:
            mw = WCS(fits.Header.fromstring(str(q["wcs"].item())))
            xx, yy = mw.all_world2pix(pra, pdec, 0)
            xx = np.rint(xx / 8).astype(int)
            yy = np.rint(yy / 8).astype(int)
            ny, nx = q["valid"].shape
            mask &= (
                (xx >= 0)
                & (xx < nx)
                & (yy >= 0)
                & (yy < ny)
                & q["valid"][np.clip(yy, 0, ny - 1), np.clip(xx, 0, nx - 1)]
            )
        kind = "separate-telescope gr detections; joint two-band WCS; field calibrated to native LS"
    elif arm == "sdss":
        mask = sdmask(pra, pdec, fs)
        kind = "SDSS resolved field windows with score >0.6; clean source flags"
    elif len(mfiles) == 4:
        mask = support(mfiles, pra, pdec)
        kind = "joint native gr mask and weight"
    else:
        return dict(status="incomplete_native_support", usable_sources=len(a))
    mask &= gx * gx + gy * gy <= 8.9**2
    ix = np.floor((x - axis[0]) / px + 0.5).astype(int)
    iy = np.floor((y - axis[0]) / px + 0.5).astype(int)
    keep = (ix >= 0) & (iy >= 0) & (ix < len(axis)) & (iy < len(axis))
    keep &= mask[np.clip(iy, 0, len(axis) - 1), np.clip(ix, 0, len(axis) - 1)]
    a, x, y = a[keep], x[keep], y[keep]
    if len(a) < 12:
        return dict(status="too_few_usable_sources", usable_sources=len(a), kind=kind)
    # Condition all comparisons on the same faint cut and empirical magnitude reach.
    lim = np.quantile(a[:, 2:4], 0.92, axis=0)
    k = (a[:, 2:4] <= lim).all(1)
    a, x, y = a[k], x[k], y[k]
    model = {
        "ps1": DATA / "resources/isochrones/ps1/bressan2012/iso_a12.0_z0.00010.dat",
        "sdss": ARCHIVE / "templates/sdss-12-00010.dat",
        "cadc": ARCHIVE / "templates/des-12-00010.dat",
        "delve": ARCHIVE / "templates/des-12-00010.dat",
    }[arm]
    hdr, m = table(model)
    names = ("gP1", "rP1") if arm == "ps1" else ("g", "r")
    locus = m[:, [hdr.index(k) for k in names]]
    tree = cKDTree(locus)
    native = read(out / "fits" / (cid + ".json"))
    base = native["conditional_backgrounds"][0]
    dms = np.array([d["dm"] for d in base["by_distance"]])
    core = np.clip(1.5 * float(r["rh_arcmin"]), 0.5, 2)

    def aperture(cx, cy):
        rr = (gx - cx) ** 2 + (gy - cy) ** 2
        on_area = np.count_nonzero(mask & (rr <= core**2)) * px**2
        off_area = (
            np.count_nonzero(mask & (rr > (1.8 * core) ** 2) & (rr < (4 * core) ** 2))
            * px**2
        )
        if on_area < 0.65 * np.pi * core**2 or off_area < 1.2 * on_area:
            return None
        ss = (x - cx) ** 2 + (y - cy) ** 2
        return (
            (ss <= core**2),
            ((ss > (1.8 * core) ** 2) & (ss < (4 * core) ** 2)),
            on_area,
            off_area,
        )

    ap = aperture(0, 0)
    if ap is None:
        return dict(
            status="insufficient_joint_area",
            kind=kind,
            usable_sources=len(a),
            core_arcmin=float(core),
        )
    sample = [ap]
    for cx in np.arange(-7, 7.01, max(0.6, 1.1 * core)):
        for cy in np.arange(-7, 7.01, max(0.6, 1.1 * core)):
            if np.hypot(cx, cy) < 2.5 * core:
                continue
            control = aperture(cx, cy)
            if (
                control is not None
                and 0.8 < control[2] / ap[2] < 1.25
                and 0.6 < control[3] / ap[3] < 1.6
            ):
                sample.append(control)
    on = np.array([q[0] for q in sample], dtype=int)
    off = np.array([q[1] for q in sample], dtype=int)
    frac = np.array([q[2] / (q[2] + q[3]) for q in sample])
    stats = []
    counts = []
    for dm in dms:
        _, nearest = tree.query(a[:, 2:4] - dm, k=16)
        cmd = (
            np.min(
                np.sum(
                    (
                        (a[:, None, 2:4] - dm - locus[nearest])
                        / np.hypot(a[:, None, 4:6], 0.055)
                    )
                    ** 2,
                    axis=-1,
                ),
                axis=1,
            )
            < 6.25
        )
        non = on @ cmd
        noff = off @ cmd
        stats.append(-np.log10(np.maximum(binom.sf(non - 1, non + noff, frac), 1e-100)))
        counts.append([int(non[0]), int(noff[0])])
    stats = np.array(stats)
    imax = int(np.argmax(stats[:, 0]))
    control = stats[:, 1:].max(0)
    support_dir = out / "photometry"
    support_dir.mkdir(exist_ok=True)
    np.savez_compressed(
        support_dir / (cid + "-" + arm + ".npz"),
        gr=a[:, 2:4],
        errors=a[:, 4:6],
        xy=np.stack([x, y]),
        on=ap[0],
        off=ap[1],
        mask=mask,
        axis=axis,
        iso=locus,
    )

    return dict(
        status="measured",
        kind=kind,
        source=(
            meta["g"].get("collection", "CADC")
            if arm == "cadc"
            else "archive" if raw else "local_DR12_PRIMARY"
        ),
        usable_sources=len(a),
        core_arcmin=float(core),
        area_on=ap[2],
        area_off=ap[3],
        sample_faint_limits=lim.tolist(),
        dms=dms.tolist(),
        counts=counts,
        central_score=stats[:, 0].tolist(),
        best_dm=float(dms[imax]),
        control_n=len(control),
        control_k=int(sum(control >= stats[imax, 0])),
        control_tail=(1 + int(sum(control >= stats[imax, 0]))) / (1 + len(control)),
        dependent_control_apertures=True,
    )


def main(out):
    d = out / "phot"
    d.mkdir(exist_ok=True)
    rows = {r["number"]: r for r in read_csv(MASTER)}
    for cid, g in read(out / "mapping.json").items():
        if not (out / "fits" / (cid + ".json")).exists():
            continue
        for arm in ("ps1", "sdss", "delve", "cadc"):
            path = d / (cid + "-" + arm + ".json")
            if path.exists() and read(path).get("status") == "measured":
                updates = (
                    list((out / "pixels" / cid).glob("ps1-*-widewt.fits.gz"))
                    if arm == "ps1"
                    else []
                )
                if arm == "cadc":
                    updates = [out / "native" / (cid + ".json")]
                if (
                    out / "photometry" / (cid + "-" + arm + ".npz")
                ).is_file() and path.stat().st_mtime >= max(
                    (f.stat().st_mtime for f in updates if f.exists()), default=0
                ):
                    continue
            try:
                result = measure(out, cid, g, rows[g["anchor"]], arm)
            except Exception as e:
                result = dict(status="unavailable", reason=repr(e))
            write_json(path, result)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
