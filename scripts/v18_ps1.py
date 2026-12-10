"""Targeted PS1 DR2 stack CMD cross-check at the frozen positions."""

import argparse
import csv
import hashlib
from concurrent.futures import ThreadPoolExecutor
import io
import json
import math
from pathlib import Path

import numpy as np
import requests
from scipy.spatial import cKDTree

from scripts.v17_verify import rows

URL = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/stack.csv"
COLUMNS = (
    "objID,raStack,decStack,gPSFMag,gPSFMagErr,rPSFMag,rPSFMagErr,iPSFMag,iKronMag"
)
MAX_ROWS = 8000


def evaluate(pair):
    r, locus = pair
    ra, dec, dm = map(float, (r["ra_deg"], r["dec_deg"], r["profile_dm"] or r["dm"]))
    key = r["number"]
    rh = float(r["radius_arcmin"] or r["rh_arcmin"])
    core = max(0.6, min(4, 1.5 * rh))
    off0 = max(2.5 * core, 2.0)
    side = min(15, max(5, off0 + 3))
    if dec < -30 - side / 60:
        return key, dict(state="outside_PanSTARRS_sky")
    params = dict(
        ra=ra, dec=dec, radius=side / 60, pagesize=MAX_ROWS, columns="[" + COLUMNS + "]"
    )
    try:
        response = requests.get(URL, params=params, timeout=(7, 18))
        response.raise_for_status()
    except requests.RequestException as e:
        return key, dict(state="archive_access_failed", error=type(e).__name__)
    native = list(csv.DictReader(io.StringIO(response.text)))
    rec = dict(
        state="measured",
        catalog="Pan-STARRS DR2 StackObjectThin via MAST",
        rows=len(native),
        response_sha256=hashlib.sha256(response.content).hexdigest(),
        query_radius_arcmin=side,
        original_scan_DM=dm,
    )
    if len(native) == MAX_ROWS or len(native) < 3:
        return key, dict(rec, state="insufficient_or_capped_archive_rows")
    cond = json.loads(r["conditions_core_off_matched"] or "{}")
    ebv = (cond.get("EBV") or [None])[0]
    vals = np.array(
        [[float(s[k] or "nan") for k in COLUMNS.split(",")[1:]] for s in native]
    )
    rad = (
        np.hypot(
            (vals[:, 0] - ra + 180) % 360 - 180,
            (vals[:, 1] - dec) / math.cos(math.radians(dec)),
        )
        * math.cos(math.radians(dec))
        * 60
    )
    quality = (
        (vals[:, 3] > 0.0)
        & (vals[:, 5] > 0.0)
        & (vals[:, 3] < 0.22)
        & (vals[:, 5] < 0.22)
        & (vals[:, 2] > 10)
        & (vals[:, 4] > 10)
        & (vals[:, 6] > 10)
        & (vals[:, 7] > 10)
        & (vals[:, 6] - vals[:, 7] < 0.05)
    )
    mag = vals[:, [2, 4]]
    err = vals[:, [3, 5]]
    rec.update(
        quality_gr_psf=int(quality.sum()),
        g0_faint09_uncalibrated=(
            float(np.quantile(mag[quality, 0], 0.9)) if quality.any() else None
        ),
    )
    if ebv is None or not quality.any():
        return key, dict(rec, state="missing_local_extinction_or_usable_PS1_sources")
    mag = mag[quality] - np.array([3.172, 2.271]) * ebv
    err = err[quality]
    rad = rad[quality]
    _, near = cKDTree(locus).query(mag - dm, k=min(16, len(locus)))
    model = locus[near] + dm
    cmd = ((mag[:, None, :] - model) ** 2 / (err[:, None, :] ** 2 + 0.055**2)).sum(
        axis=2
    ).min(axis=1) < 2.5**2
    a = int((cmd & (rad <= core)).sum())
    b = int((cmd & (rad > off0) & (rad <= side)).sum())
    area = core**2 / (side**2 - off0**2)
    rec.update(
        core_arcmin=core,
        annulus_arcmin=[off0, side],
        reddening_ebv=ebv,
        cmd_on=a,
        cmd_off=b,
        area_scaled_excess=a - area * b,
        excess_poisson_scale=np.sqrt(a + area**2 * b),
        model="PS1 native PARSEC 12 Gyr Z=0.0001 at archived DM; geometric area, conditional diagnostic",
        exposure_independence="Pan-STARRS telescope, separate exposures from DR11",
    )
    return key, rec


def main(master, model, out, *, ebv=None, previous=None):
    cols = next(
        line[1:].split()
        for line in model.read_text().splitlines()
        if line.startswith("#") and "M_ini" in line and "gP1" in line
    )
    locus = np.loadtxt(model, usecols=[cols.index(k) for k in ("gP1", "rP1")])
    inputs = [r for r in rows(master) if r["assessment"] == "1"]
    ext = json.loads(ebv.read_text()) if ebv else {}
    prior = (
        {r["id"]: r for r in map(json.loads, previous.read_text().splitlines())}
        if previous
        else {}
    )
    for r in inputs:
        if not r["conditions_core_off_matched"] and r["number"] in ext:
            r["conditions_core_off_matched"] = json.dumps(dict(EBV=[ext[r["number"]]]))

    def one(row):
        key = row["number"]
        if key in prior and (
            prior[key]["state"] != "missing_local_extinction_or_usable_PS1_sources"
            or key not in ext
        ):
            return key, {k: v for k, v in prior[key].items() if k != "id"}
        return evaluate((row, locus))

    with ThreadPoolExecutor(4) as pool:
        with out.open("w") as f:
            for key, r in pool.map(one, inputs):
                f.write(json.dumps({"id": key, **r}, allow_nan=False) + "\n")
                f.flush()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("master", "model", "out"):
        p.add_argument(arg, type=Path)
    p.add_argument("--ebv", type=Path)
    p.add_argument("--previous", type=Path)
    main(**vars(p.parse_args()))
