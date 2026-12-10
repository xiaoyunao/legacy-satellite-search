"""Resolve a pending fitted centre using individual native coadd pixels including brick borders."""

from pathlib import Path

import fitsio
import numpy as np
from astropy.wcs import WCS

from scripts.v14_post_images import ROOT, WCS_KEYS
from scripts.v15_candidate import read
from scripts.v16_modes import bricks, matches, crop
from scripts.v16_entry import OUT
from ls_satsearch.run import write_json


def pixel(path, ra, dec):
    if not path.exists():
        return None
    with fitsio.FITS(path) as hd:
        hdu = hd[1]
        w = WCS({k: v for k, v in dict(hdu.read_header()).items() if k.startswith(WCS_KEYS)}, naxis=2)
        x, y = np.rint(w.world_to_pixel_values(ra, dec)).astype(int)
        h, w = hdu.get_dims()
        if 0 <= x < w and 0 <= y < h:
            v = float(hdu[y : y + 1, x : x + 1][0, 0])
            return v if np.isfinite(v) else None
    return None


def resolve(row):
    path = OUT / "branches/outcomes" / (row["number"] + ".json")
    o = read(path)
    if o["state"] != "pending_native_image" or o.get("wcs_recheck"):
        return
    m = row["mode"]
    ra, dec = map(float, (m["fit_ra_deg"], m["fit_dec_deg"]))
    region = read(row["scan"])["config"].get("region", "south")
    b = bricks(region)
    # Only adjoining brick centres; exact inclusion uses each image WCS below.
    dx = ((b["RA"] - ra + 180) % 360 - 180) * np.cos(np.deg2rad(dec))
    candidates = b["BRICKNAME"][(abs(dx) < 0.32) & (abs(b["DEC"] - dec) < 0.32)]
    tested = []
    for raw in candidates:
        name = raw.decode().strip() if isinstance(raw, bytes) else str(raw).strip()
        root = ROOT / region / "coadd" / name[:3] / name
        data = {
            f"{band}_{kind}": pixel(root / f"legacysurvey-{name}-{kind}-{band}.fits.fz", ra, dec)
            for band in "gr"
            for kind in ("image", "invvar")
        }
        tested.append(dict(brick=name, values=data))
    valid = any(
        all(v is not None for v in b["values"].values())
        and all(b["values"][f"{band}_invvar"] > 0 for band in "gr")
        for b in tested
    )
    o["wcs_recheck"] = dict(bricks=tested, valid=valid)
    if valid and o["images"]["bands"] >= 4:
        o["images"]["center_supported"] = True
        if o["images"]["suspect"] >= 2:
            o["state"] = "native_image_residuals"
        else:
            sky = matches(row, dual=True, source=crop)
            o["sky"] = sky
            o["state"] = (
                "matched_sky_supported"
                if sky["N"] >= 16 and sky["k"] == 0
                else "control_or_background_limited"
            )
    elif not valid:
        o["state"] = "unassessable_native_center"
    write_json(path, o)
