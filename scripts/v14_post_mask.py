"""Trace the original S01/S28 work raster to coadd WCS pixels and census labels."""

import os
from pathlib import Path
import fitsio
import numpy as np
import astropy.units as u
from astropy.wcs import WCS
import matplotlib.pyplot as plt
from ls_satsearch.data import load_bricks, regional_primary, select
from ls_satsearch.fields import Census
from ls_satsearch.run import write_json
from ls_satsearch.search import CMD
from scripts.v14_post_review import DATA, OUT, read
from scripts.v14_post_photometry import local_data
from scripts.v14_tan_native import coadd_values


def page(row, bricks, census, root):
    field, area, raw, sample, valid, mags, model, cfg, ids = local_data(row, 46.1)
    mode = row["mode"]
    ra0, dec0, dm, rh = [
        float(mode[k]) for k in ("fit_ra_deg", "fit_dec_deg", "fit_dm", "fit_rh_arcmin")
    ]
    x, y = field.xy(ra0, dec0)
    step = 2 * field.limit / len(area)
    axis = (np.arange(len(area)) + 0.5) * step - field.limit
    ix, iy = [np.flatnonzero(abs(axis - c) <= 46) for c in (x, y)]
    xx, yy = np.meshgrid(axis[ix], axis[iy])
    ra, dec = field.sky(xx, yy)
    orig = area[np.ix_(iy, ix)]
    inside = (abs(xx - x) < 45) & (abs(yy - y) < 45)
    scan = read(row["scan"])
    survey = scan["field"]["survey"]
    region = cfg.get("region", "south")
    ci = census.bits[census.grid.lonlat_to_healpix(ra * u.deg, dec * u.deg)]
    accepted = census.accept(ra, dec, survey)
    footprint = np.zeros(orig.shape, bool)
    gr = np.zeros(orig.shape, np.uint8)
    bits = np.zeros(orig.shape, np.int64)
    paths = []
    ccds = {}
    edges = []
    brick_depth = np.zeros(orig.shape, bool)
    for b in bricks[
        (abs(bricks["DEC"] - dec0) < 1.15)
        & (abs((bricks["RA"] - ra0 + 180) % 360 - 180) * np.cos(np.deg2rad(dec0)) < 1.25)
    ]:
        mask = (
            ((ra - b["RA1"]) % 360 < (b["RA2"] - b["RA1"]) % 360)
            & (dec >= b["DEC1"])
            & (dec < b["DEC2"])
        )
        if not mask.any():
            continue
        name = b["BRICKNAME"].strip()
        base = root / region / "coadd" / name[:3] / name
        pre = base / f"legacysurvey-{name}"
        for kind, bit in [("maskbits", 0), ("nexp-g", 1), ("nexp-r", 2)]:
            p = Path(f"{pre}-{kind}.fits.fz")
            if not p.exists():
                continue
            ok, v = coadd_values(p, ra[mask], dec[mask])
            if bit:
                gr[mask] += bit * (ok & (v > 0)).astype(np.uint8)
            else:
                bits[mask] = v
                footprint[mask] = ok
        paths.append(name)
        brick_depth[mask] = b["PSFDEPTH_G"] > 0 and b["PSFDEPTH_R"] > 0
        edges.append(
            field.xy(
                np.array([b["RA1"], b["RA2"], b["RA2"], b["RA1"], b["RA1"]]),
                np.array([b["DEC1"], b["DEC1"], b["DEC2"], b["DEC2"], b["DEC1"]]),
            )
        )
        cpath = Path(f"{pre}-ccds.fits")
        if cpath.exists():
            with fitsio.FITS(cpath) as hd:
                names = {k.lower(): k for k in hd[1].get_colnames()}
                keys = "filter expnum ccdname crpix1 crpix2 crval1 crval2 cd1_1 cd1_2 cd2_1 cd2_2 width height".split()
                if not all(k in names for k in keys):
                    continue
                for c in hd[1].read(columns=[names[k] for k in keys], lower=True):
                    if c["filter"].strip() not in ("g", "r"):
                        continue
                    key = (int(c["expnum"]), c["ccdname"].strip())
                    if key in ccds:
                        continue
                    w = WCS(naxis=2)
                    w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
                    w.wcs.crval = [c["crval1"], c["crval2"]]
                    w.wcs.crpix = [c["crpix1"], c["crpix2"]]
                    w.wcs.cd = [[c["cd1_1"], c["cd1_2"]], [c["cd2_1"], c["cd2_2"]]]
                    a, d = w.all_pix2world(
                        np.array([0, 1, 1, 0, 0]) * c["width"],
                        np.array([0, 0, 1, 1, 0]) * c["height"],
                        0,
                    )
                    ccds[key] = field.xy(a, d)
    veto = sum(1 << k for k in set([0, *cfg["reject_maskbits"]]))
    native = footprint & (gr == 3) & ((bits & veto) == 0)
    # Regional camera-primary is applied only if registered for the field.
    primary = scan["field"].get("native_primary", cfg.get("regional_primary", region == "north"))
    verify = native & accepted & brick_depth
    if primary:
        verify &= regional_primary(ra, dec, region)
    spans = {
        "wide": inside,
        "fit": np.hypot(xx - x, yy - y) <= 3.5 * rh,
        "core": np.hypot(xx - x, yy - y) <= 1.5 * rh,
        "off": (np.hypot(xx - x, yy - y) > 3.5 * rh) & (np.hypot(xx - x, yy - y) <= 6 * rh),
    }
    reasons = [
        ("missing product", ~footprint),
        ("no common exposure", gr != 3),
        ("optical mask", (bits & veto) != 0),
        ("census rejects", ~accepted),
        ("brick depth cut", ~brick_depth),
        ("residual work mask", ~orig),
    ]
    label = np.zeros(orig.shape, int)
    for j, (k, a) in reversed(list(enumerate(reasons, 1))):
        label[a] = j
    vals = {}
    for name, m in spans.items():
        vals[name] = dict(
            n=int(m.sum()),
            original=int((m & orig).sum()),
            native=int((m & native).sum()),
            reconstructed=int((m & verify).sum()),
            xor=int((m & (orig != verify)).sum()),
            exclusive={k: int((m & (label == j)).sum()) for j, (k, _) in enumerate(reasons, 1)},
            overlapping={
                "missing_g": int((m & ((gr & 1) == 0)).sum()),
                "missing_r": int((m & ((gr & 2) == 0)).sum()),
                **{f"ls_{k}": int((m & ((bits & (1 << k)) != 0)).sum()) for k in (0, 1, 5, 6, 10, 19)},
                **{f"census_{k}": int((m & ((ci & k) != 0)).sum()) for k in (8, 16, 32, 64, 128)},
                "other_survey": int((m & ((ci & 3) != survey)).sum()),
            },
        )
    gx, gy = field.xy(raw["RA"], raw["DEC"])
    rr = np.hypot(gx - x, gy - y)
    typ = np.char.strip(raw["TYPE"].astype("U")) == "PSF"
    star_counts = {}
    local = (abs(gx - x) <= 45) & (abs(gy - y) <= 45)
    for key, mask in [
        ("production", orig),
        ("reconstructed", verify),
        ("native_without_census", native),
    ]:
        work = area.copy()
        work[np.ix_(iy, ix)] = mask
        s, _, v, _, ok = select(raw, field, work, cfg)
        jj = np.flatnonzero(ok & local)
        err = np.column_stack(
            [1.0857362 / (raw["FLUX_" + b][jj] * np.sqrt(raw["FLUX_IVAR_" + b][jj])) for b in "GR"]
        )
        take = CMD.top_hat(mags[jj], err, dm, model[2])
        selected = np.zeros(len(raw), bool)
        selected[jj[take]] = True
        star_counts[key] = {}
        for name, w in [
            ("wide", local),
            ("core", rr <= 1.5 * rh),
            ("off", (rr > 3.5 * rh) & (rr <= 6 * rh)),
        ]:
            a = float((mask & spans[name]).sum() * step**2)
            star_counts[key][name] = dict(
                area=a,
                raw_psf=int((w & typ).sum()),
                selected_psf=int((w & ok).sum()),
                cmd=int((w & selected).sum()),
            )
    num = row["number"]
    ext = [
        (axis[ix[0]] - x - step / 2),
        (axis[ix[-1]] - x + step / 2),
        (axis[iy[0]] - y - step / 2),
        (axis[iy[-1]] - y + step / 2),
    ]
    from matplotlib.colors import ListedColormap, BoundaryNorm
    from matplotlib.patches import Patch

    cmap = ListedColormap(["#edf3f5", "#333333", "#516f9a", "#d78930", "#9671ad", "#52aba1", "#b33649"])
    fig, axs = plt.subplots(2, 3, figsize=(12, 8.8))
    fig.subplots_adjust(bottom=0.14, top=0.91, wspace=0.3, hspace=0.36)
    for ax, img, title in zip(
        axs.flat,
        [gr == 3, (bits & veto) != 0, accepted, orig, label, ci & 248],
        [
            "Common native g/r",
            "Native optical veto",
            "Census accepts this stratum",
            "Saved working support",
            "Exclusive loss (see key)",
            "Census bad bits and CCD outlines",
        ],
    ):
        ax.imshow(
            img,
            origin="lower",
            extent=ext,
            interpolation="nearest",
            cmap=cmap if title.startswith("Exclusive") else "viridis",
            norm=BoundaryNorm(np.arange(-0.5, 7), 7) if title.startswith("Exclusive") else None,
        )
        ax.set(
            xlim=(-45, 45), ylim=(-45, 45), xlabel="East (arcmin)", ylabel="North (arcmin)", title=title
        )
        ax.plot(0, 0, "r+", ms=7)
    for ex, ey in edges:
        axs[0, 0].plot(ex - x, ey - y, "w-", lw=0.35, alpha=0.55)
    for ex, ey in ccds.values():
        axs[1, 2].plot(ex - x, ey - y, color="white", lw=0.22, alpha=0.17)
    fig.legend(
        handles=[
            Patch(color=cmap.colors[j], label=k)
            for j, k in enumerate(["Usable"] + [r[0] for r in reasons])
        ],
        loc="lower center",
        ncol=4,
        frameon=False,
    )
    fig.suptitle(f"{num}   |   DR11 exposure, sample selection and footprint")
    fig.savefig(OUT / f"{num}_mask.png", dpi=135)
    plt.close(fig)
    from scipy.ndimage import label as connected, find_objects

    components, n = connected((~orig) & inside)
    features = []
    for j, sl in enumerate(find_objects(components), 1):
        if sl is None:
            continue
        yy1, xx1 = sl
        a = components[sl] == j
        if a.sum() * step**2 < 0.25:
            continue
        features.append(
            dict(
                area_arcmin2=float(a.sum() * step**2),
                size_arcmin=[round((s.stop - s.start) * step, 2) for s in (xx1, yy1)],
                dominant=reasons[int(np.bincount(label[sl][a]).argmax()) - 1][0],
                bright_fraction=float(np.mean((bits[sl][a] & 2) != 0)),
            )
        )
    dims = [np.hypot(np.diff(ex), np.diff(ey))[:2] for ex, ey in ccds.values()]
    write_json(
        OUT / f"{num}_mask.json",
        dict(
            pixel_arcsec=step * 60,
            shape=area.shape,
            bricks=paths,
            ccd_count=len(ccds),
            ccd_first_edge_angle_deg=(
                float(
                    np.median(
                        [
                            np.rad2deg(np.arctan2(np.diff(ey)[0], np.diff(ex)[0])) % 180
                            for ex, ey in ccds.values()
                        ]
                    )
                )
                if dims
                else None
            ),
            ccd_sides_arcmin=np.median(dims, axis=0).tolist() if dims else [],
            source_counts=star_counts,
            area=vals,
            components=sorted(features, key=lambda z: -z["area_arcmin2"])[:35],
        ),
    )


if __name__ == "__main__":
    root = Path(os.environ["LS_DR11_ROOT"])
    census = Census(DATA)
    bricks = load_bricks(root)
    for r in read(OUT / "bindings.private.json"):
        if r["number"] in ("S01", "S28") and (
            not (OUT / (r["number"] + "_mask.json")).exists()
            or "fit" not in read(OUT / (r["number"] + "_mask.json"))["area"]
        ):
            page(r, bricks, census, root)
            print(r["number"], flush=True)
