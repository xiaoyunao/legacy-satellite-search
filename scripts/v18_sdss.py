"""Test the archived distance solutions in targeted SDSS DR18 photometry."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
from io import StringIO
import json
from pathlib import Path

import numpy as np
import requests
from scipy.spatial import cKDTree
from scripts.v17_verify import rows

URL = "https://skyserver.sdss.org/dr18/SkyServerWS/SearchTools/SqlSearch"
LIMIT = 5000


def check(pair):
    row, tree = pair
    n = row["number"]
    ra, dec = map(float, (row["ra_deg"], row["dec_deg"]))
    dm = float(row["profile_dm"] or row["dm"])
    if dec < -25.0:
        return dict(id=n, state="outside_SDSS_imaging_declination_range")
    rh = float(row["radius_arcmin"] or row["rh_arcmin"])
    core = min(4, max(0.6, 1.5 * rh))
    bmin = max(2.0, 2.5 * core)
    side = max(5.0, bmin + 3)
    query = (
        f"SELECT TOP {LIMIT} p.ra,p.dec,p.psfMag_g-p.extinction_g AS g0,p.psfMag_r-p.extinction_r AS r0,"
        f"p.psfMagErr_g,p.psfMagErr_r FROM PhotoPrimary p JOIN dbo.fGetNearbyObjEq({ra},{dec},{side}) n "
        "ON p.objid=n.objid WHERE p.type=6 AND p.clean=1 AND p.psfMagErr_g>0 AND p.psfMagErr_g<0.22 "
        "AND p.psfMagErr_r>0 AND p.psfMagErr_r<0.22"
    )
    try:
        reply = requests.get(URL, params=dict(cmd=query, format="csv"), timeout=(7, 14))
        reply.raise_for_status()
    except requests.RequestException as e:
        return dict(id=n, state="archive_access_failed", error=type(e).__name__)
    lines = [s for s in reply.text.splitlines() if not s.startswith("#")]
    reader = csv.DictReader(StringIO("\n".join(lines)))
    needed = ["ra", "dec", "g0", "r0", "psfMagErr_g", "psfMagErr_r"]
    if not reader.fieldnames or not set(needed) <= set(reader.fieldnames):
        return dict(id=n, state="query_schema_unavailable")
    a = np.array([[float(r[k]) for k in needed] for r in reader])
    info = dict(
        id=n,
        state="measured",
        catalog="SDSS DR18",
        rows=len(a),
        radius_arcmin=side,
        dm=dm,
        response_sha256=hashlib.sha256(reply.content).hexdigest(),
    )
    if len(a) < 6 or len(a) == LIMIT:
        return dict(info, state="no_usable_or_capped_catalog_response")
    rad = 60 * np.hypot(
        ((a[:, 0] - ra + 180) % 360 - 180) * np.cos(np.deg2rad(dec)), a[:, 1] - dec
    )
    _, ix = tree.query(a[:, 2:4] - dm, k=16)
    fit = (
        (a[:, None, 2:4] - dm - tree.data[ix]) ** 2 / (a[:, None, 4:6] ** 2 + 0.055**2)
    ).sum(axis=2).min(axis=1) < 2.5**2
    signal = int(sum((rad <= core) & fit))
    back = int(sum((rad > bmin) & fit))
    alpha = core**2 / (side**2 - bmin**2)
    return dict(
        info,
        on=signal,
        off=back,
        area_scaled_excess=signal - alpha * back,
        excess_poisson_scale=np.sqrt(signal + alpha**2 * back),
        g0_faint09=float(np.quantile(a[:, 2], 0.9)),
        caveat="geometric annulus; contiguous SDSS coverage within the field is assumed for this diagnostic",
    )


def main(master, model, out):
    header = next(
        s[1:].split()
        for s in model.read_text().splitlines()
        if "int_IMF" in s and "M_ini" in s
    )
    tree = cKDTree(np.loadtxt(model, usecols=[header.index(q) for q in ("g", "r")]))
    with ThreadPoolExecutor(4) as pool, out.open("w") as f:
        for r in pool.map(
            check, [(r, tree) for r in rows(master) if r["assessment"] == "1"]
        ):
            f.write(json.dumps(r, allow_nan=False) + "\n")
            f.flush()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for v in ("master", "model", "out"):
        p.add_argument(v, type=Path)
    main(**vars(p.parse_args()))
