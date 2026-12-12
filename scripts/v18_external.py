"""Gaia DR3 and public DESI DR1 stellar measurements at fixed contributor positions."""

import argparse
from functools import lru_cache
from io import BytesIO
import tarfile
import os
from pathlib import Path
import hashlib

from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy_healpix import HEALPix
import fitsio
import numpy as np
from scipy.stats import chi2

from ls_satsearch.run import read_csv, sha, write_json
from scripts.v14_post_review import DATA, read
from scripts.v18_objects import LABELS

GAIA = Path("/global/cfs/cdirs/cosmo/data/gaia/dr3/healpix")
RVS = Path(
    "/global/cfs/cdirs/desi/public/dr1/vac/dr1/mws/iron/v1.0/mwsall-pix-iron.fits"
)
KEYS = (
    "SOURCE_ID",
    "RA",
    "DEC",
    "REF_EPOCH",
    "RA_ERROR",
    "DEC_ERROR",
    "PMRA",
    "PMDEC",
    "PMRA_ERROR",
    "PMDEC_ERROR",
    "PMRA_PMDEC_CORR",
    "PARALLAX",
    "PARALLAX_ERROR",
    "RUWE",
    "VISIBILITY_PERIODS_USED",
    "DUPLICATED_SOURCE",
    "PHOT_G_MEAN_MAG",
    "RADIAL_VELOCITY",
    "RADIAL_VELOCITY_ERROR",
    "RV_NB_TRANSITS",
)


@lru_cache(maxsize=4)
def tile(index):
    path = GAIA / f"healpix-{index:05d}.fits"
    rows = fitsio.read(path, ext=1, columns=list(KEYS))
    # CFS tiles are partitioned on published DR3 positions. A cross-release
    # source identifier can still encode a neighbouring pixel.
    spatial = HEALPix(nside=32, order="nested").lonlat_to_healpix(
        rows["RA"] * u.deg, rows["DEC"] * u.deg
    )
    if len(rows) and np.mean(spatial == index) < 0.99:
        raise ValueError("Unexpected Gaia position index")
    return rows


def cone(ra, dec, r):
    p = HEALPix(nside=32, order="nested")
    ids = p.cone_search_lonlat(ra * u.deg, dec * u.deg, r * u.deg)
    allstars = np.concatenate([tile(int(i)) for i in ids])
    pos = SkyCoord(ra, dec, unit="deg")
    distance = pos.separation(SkyCoord(allstars["RA"], allstars["DEC"], unit="deg"))
    return allstars[distance.deg <= r], ids.tolist()


def pm_summary(a):
    y = np.column_stack((a["PMRA"], a["PMDEC"]))
    err = np.column_stack((a["PMRA_ERROR"], a["PMDEC_ERROR"]))
    cov = np.zeros((len(y), 2, 2))
    cov[:, 0, 0] = err[:, 0] ** 2
    cov[:, 1, 1] = err[:, 1] ** 2
    cov[:, 0, 1] = cov[:, 1, 0] = np.prod(err, axis=1) * a["PMRA_PMDEC_CORR"]
    cov[:, 0, 0] += 0.12**2
    cov[:, 1, 1] += 0.12**2
    inv = np.linalg.inv(cov)
    vc = np.linalg.inv(inv.sum(axis=0))
    avg = vc @ np.einsum("ijk,ik->j", inv, y)
    diff = y - avg
    ts = np.einsum("ij,ijk,ik->", diff, inv, diff)
    return avg, vc, float(ts)


def quality(t):
    good = np.isfinite(
        np.column_stack(
            [
                t[k]
                for k in (
                    "PMRA",
                    "PMDEC",
                    "PMRA_ERROR",
                    "PMDEC_ERROR",
                    "PARALLAX",
                    "PARALLAX_ERROR",
                    "PMRA_PMDEC_CORR",
                )
            ]
        )
    ).all(axis=1)
    return (
        good
        & (t["RUWE"] < 1.4)
        & (~t["DUPLICATED_SOURCE"].astype(bool))
        & (t["VISIBILITY_PERIODS_USED"] >= 9)
        & (t["PMRA_ERROR"] > 0)
        & (t["PMDEC_ERROR"] > 0)
        & (t["PARALLAX_ERROR"] > 0)
    )


def rec(t):
    return {
        k: (
            int(t[k])
            if k in ("SOURCE_ID", "RV_NB_TRANSITS", "VISIBILITY_PERIODS_USED")
            else (
                bool(t[k])
                if k == "DUPLICATED_SOURCE"
                else float(t[k]) if np.isfinite(t[k]) else None
            )
        )
        for k in KEYS
    }


def gaia_check(row, members, *, matches_only=False):
    ra, dec = [float(row[k]) for k in ("ra_deg", "dec_deg")]
    stars, tiles = cone(ra, dec, 0.20)
    center = SkyCoord(ra, dec, unit="deg")
    result = dict(
        status="measured",
        tiles=tiles,
        cone_arcmin=12,
        gaia_rows=len(stars),
        contributors_available=members is not None,
        informative=0,
    )
    if members is None or not len(stars):
        return result, []
    keep = np.flatnonzero(members["probability"] >= 0.20)
    ls = SkyCoord(*members["ra_dec"][keep].T, unit="deg")
    matches = []
    gaia_rv = []
    sy = SkyCoord(stars["RA"], stars["DEC"], unit="deg")
    # A coadd is a multi-epoch observation. Bracket the LS imaging epochs when no
    # single exposure epoch is applicable, and report the adopted epoch of each match.
    pmra = np.nan_to_num(stars["PMRA"], nan=0.0)
    pmdec = np.nan_to_num(stars["PMDEC"], nan=0.0)
    if len(keep) == 0:
        return result, []
    distances = np.full(len(ls), np.inf)
    best = np.zeros(len(ls), int)
    epochs = np.zeros(len(ls))
    for epoch in (2013.0, 2016.0, 2019.0, 2022.0, 2024.0):
        dt = epoch - stars["REF_EPOCH"]
        coord = SkyCoord(
            (stars["RA"] + dt * pmra / 3.6e6 / np.cos(np.deg2rad(stars["DEC"]))) % 360,
            stars["DEC"] + dt * pmdec / 3.6e6,
            unit="deg",
        )
        ix, d, _ = ls.match_to_catalog_sky(coord)
        improve = d.arcsec < distances
        distances[improve], best[improve], epochs[improve] = (
            d.arcsec[improve],
            ix[improve],
            epoch,
        )
    used = set()
    observed = []
    for i in np.argsort(distances):
        j = int(best[i])
        if distances[i] > 0.65 or j in used:
            continue
        used.add(j)
        observed.append(j)
        g = stars[j]
        matches.append(
            dict(
                contributor=members["source_id"][keep[i]].tolist(),
                membership=float(members["probability"][keep[i]]),
                separation_arcsec=float(distances[i]),
                match_epoch=epochs[i],
                quality=bool(quality(stars[[j]])[0]),
                **rec(g),
            )
        )
        if (
            np.isfinite(g["RADIAL_VELOCITY"])
            and 0 < g["RADIAL_VELOCITY_ERROR"] < 10
            and g["RV_NB_TRANSITS"] >= 5
        ):
            gaia_rv.append(matches[-1])
    if matches_only:
        return result, matches
    arr = stars[observed]
    arr = arr[quality(arr)]
    result.update(
        ls_probability_ge_0p2=len(keep),
        matched=len(matches),
        informative=len(arr),
        gaia_useful_rv=len(gaia_rv),
    )
    if len(arr):
        dm = float(row.get("profile_dm") or row["dm"])
        expected = 10 ** ((10 - dm) / 5)
        # Approximate magnitude-independent zero-point and 0.03 mas allowance.
        result["parallax_excess_3sigma"] = int(
            np.sum(
                arr["PARALLAX"] + 0.017 - expected
                > 3 * np.hypot(arr["PARALLAX_ERROR"], 0.03)
            )
        )
    if len(arr) >= 3:
        avg, cv, ts = pm_summary(arr)
        field = stars[quality(stars) & (sy.separation(center).arcmin >= 5)]
        pools = [
            np.flatnonzero(abs(field["PHOT_G_MEAN_MAG"] - a) < 0.6)
            for a in arr["PHOT_G_MEAN_MAG"]
        ]
        n = 0
        k = 0
        rng = np.random.default_rng(
            int.from_bytes(hashlib.sha256(row["number"].encode()).digest()[:4], "big")
        )
        if min(map(len, pools)) >= len(arr) + 2:
            for _ in range(256):
                taken = []
                for pool in pools:
                    taken.append(rng.choice(np.setdiff1d(pool, taken)))
                k += pm_summary(field[taken])[2] <= ts
                n += 1
        result.update(
            pm_mean=avg.tolist(),
            pm_covariance=(cv + np.eye(2) * 0.04**2).tolist(),
            common_motion_chi2=ts,
            common_motion_tail=float(chi2.sf(ts, 2 * (len(arr) - 1))),
            local_comparisons=n,
            local_as_coherent=k,
            local_coherence_tail=(k + 1) / (n + 1) if n else None,
        )
    return result, matches


def rvs_near(ra, dec):
    coords = SkyCoord(ra, dec, unit="deg")
    subset = []
    extcols = ["TARGET_RA", "TARGET_DEC"]
    detail = [
        "TARGETID",
        "VRAD",
        "VRAD_ERR",
        "FEH",
        "FEH_ERR",
        "RVS_WARN",
        "SURVEY",
        "PROGRAM",
    ]
    with fitsio.FITS(RVS) as f:
        t = f["RVTAB"]
        for start in range(0, t.get_nrows(), 150000):
            ix = np.arange(start, min(start + 150000, t.get_nrows()))
            r = t.read(rows=ix, columns=extcols)
            finite = np.isfinite(r["TARGET_RA"] + r["TARGET_DEC"])
            if not finite.any():
                continue
            sky = SkyCoord(r["TARGET_RA"][finite], r["TARGET_DEC"][finite], unit="deg")
            _, dist, _ = sky.match_to_catalog_sky(coords)
            keep = ix[finite][dist.arcmin < 12]
            if len(keep):
                subset.append(t.read(rows=keep, columns=extcols + detail))
    return np.concatenate(subset) if subset else None


def published_spectra():
    path = DATA / "resources/ufcs-cerny-18688283/MemberCatalogs_v1.1.tar.gz"
    keys = (
        "Satellite",
        "Phot_RA",
        "Phot_DEC",
        "v",
        "v_err",
        "SuspectedBinary",
        "SN",
        "N26_FeH_Median",
        "N26_FeH_AverageError_withScatter",
        "Valid_Metallicity",
        "inKinematicSample",
    )
    results = []
    with tarfile.open(path) as bundle:
        for entry in bundle.getmembers():
            if not entry.name.endswith(".fits"):
                continue
            with fits.open(BytesIO(bundle.extractfile(entry).read())) as f:
                for r in f[1].data:
                    record = {}
                    for k in keys:
                        value = r[k] if k in f[1].columns.names else None
                        if value is None:
                            record[k] = None
                        elif k == "Satellite":
                            record[k] = str(value).strip()
                        else:
                            record[k] = (
                                np.asarray(value).item() if np.isfinite(value) else None
                            )
                    if record["Phot_RA"] is not None and record["Phot_DEC"] is not None:
                        results.append(record)
    coords = SkyCoord(
        [r["Phot_RA"] for r in results], [r["Phot_DEC"] for r in results], unit="deg"
    )
    return coords, results, sha(path)


def main(work):
    data = [
        r for r in read_csv(LABELS / "science_master.csv") if r["assessment"] == "1"
    ]
    out = work / "external"
    out.mkdir(exist_ok=True)
    vac = out / "desi_dr1_rvs_local.npz"
    if not vac.exists():
        rvs = rvs_near(
            [float(r["ra_deg"]) for r in data], [float(r["dec_deg"]) for r in data]
        )
        if rvs is not None:
            np.savez_compressed(vac, rows=rvs)
    elif vac.is_file():
        with np.load(vac, allow_pickle=False) as f:
            rvs = f["rows"]
    if rvs is not None:
        sk = SkyCoord(rvs["TARGET_RA"], rvs["TARGET_DEC"], unit="deg")
    published_pos, published, checksum = published_spectra()
    for r in data:
        n = r["number"]
        path = work / "members" / (n + ".npz")
        have = path.is_file()
        dest = out / (n + ".json")
        if dest.exists() and read(dest)["member_hash"] == (sha(path) if have else None):
            continue
        if have:
            with np.load(path, allow_pickle=False) as f:
                m = {k: f[k] for k in f.files}
        else:
            m = None
        summary, gaia = gaia_check(r, m)
        linked = []
        if have and rvs is not None and len(rvs):
            keep = m["probability"] >= 0.20
            if np.any(keep):
                i, d, _ = SkyCoord(
                    *m["ra_dec"][keep].T, unit="deg"
                ).match_to_catalog_sky(sk)
                for k, j in enumerate(i):
                    if d[k].arcsec > 0.8:
                        continue
                    v = rvs[j]
                    record = {
                        c: (v[c].item() if np.isfinite(v[c]) else None)
                        for c in (
                            "TARGETID",
                            "VRAD",
                            "VRAD_ERR",
                            "FEH",
                            "FEH_ERR",
                            "RVS_WARN",
                        )
                    }
                    record.update(
                        contributor=m["source_id"][keep][k].tolist(),
                        membership=float(m["probability"][keep][k]),
                        reliable_RV=bool(v["RVS_WARN"] == 0 and 0 < v["VRAD_ERR"] < 10),
                        offset_arcsec=float(d[k].arcsec),
                        survey=str(v["SURVEY"]).strip(),
                        program=str(v["PROGRAM"]).strip(),
                    )
                    linked.append(record)
        direct = []
        if have:
            keep = m["probability"] >= 0.20
            if np.any(keep):
                k, d, _ = SkyCoord(
                    *m["ra_dec"][keep].T, unit="deg"
                ).match_to_catalog_sky(published_pos)
                for j, ix in enumerate(k):
                    if d[j].arcsec <= 0.65:
                        direct.append(
                            dict(
                                published[ix],
                                contributor=m["source_id"][keep][j].tolist(),
                                p=float(m["probability"][keep][j]),
                                offset_arcsec=float(d[j].arcsec),
                            )
                        )
        write_json(
            dest,
            dict(
                gaia_dr3=summary,
                gaia_individual=gaia,
                desi_dr1_rvs_individual=linked,
                cerny_2026_membership_spectra=direct,
                cerny_archive_sha256=checksum,
                member_hash=sha(path) if have else None,
                job=os.environ["SLURM_JOB_ID"],
            ),
        )
        print(n, summary["informative"], len(linked), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    main(p.parse_args().work)
