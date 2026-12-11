"""Extract real DR1 coadds and Redrock measurements for unique matched TARGETIDs."""

from pathlib import Path
from collections import defaultdict
import sys
import numpy as np
import fitsio
from astropy import units as u
from astropy_healpix import HEALPix
from scripts.v19_inventory import MASTER, PREV
from scripts.v18_objects import read, read_csv, write_json


def main(dest):
    out = dest / "spectra"
    out.mkdir(exist_ok=True)
    root = Path("/global/cfs/cdirs/desi/public/dr1/spectro/redux/iron/healpix")
    hp = HEALPix(nside=64, order="nested")
    refs = defaultdict(list)
    for r in read_csv(MASTER):
        if r["assessment"] != "1" or r["science_state"] == "known_positive_control":
            continue
        n = r["number"]
        e = read(PREV / "evidence/external" / (n + ".json"))
        with np.load(PREV / "evidence/members" / (n + ".npz")) as m:
            coords = dict(zip(map(tuple, m["source_id"]), m["ra_dec"]))
        for s in e["desi_dr1_rvs_individual"]:
            pos = coords[tuple(s["contributor"])]
            group = [
                g["SOURCE_ID"]
                for g in e["gaia_individual"]
                if g["contributor"] == s["contributor"]
            ]
            refs[s["TARGETID"]].append(
                dict(alias=n, ra=float(pos[0]), dec=float(pos[1]), gaia=group, **s)
            )
    summary = []
    for target, items in refs.items():
        s = items[0]
        pix = int(hp.lonlat_to_healpix(s["ra"] * u.deg, s["dec"] * u.deg))
        record = dict(target=target, matches=items)
        survey, prog = s["survey"].lower(), s["program"].lower()
        path = root / survey / prog / str(pix // 100) / str(pix)
        stem = f"{survey}-{prog}-{pix}.fits"
        try:
            with fitsio.FITS(str(path / ("redrock-" + stem))) as f:
                t = f["REDSHIFTS"]
                ix = np.flatnonzero(t.read_column("TARGETID") == target)
                if len(ix) != 1:
                    raise ValueError("Redrock target mismatch")
                row = t.read(rows=ix)[0]
                for k in (
                    "SPECTYPE",
                    "SUBTYPE",
                    "Z",
                    "ZERR",
                    "ZWARN",
                    "DELTACHI2",
                    "CHI2",
                ):
                    v = row[k]
                    record[k] = (
                        str(v).strip() if k in ("SPECTYPE", "SUBTYPE") else float(v)
                    )
            with fitsio.FITS(str(path / ("coadd-" + stem))) as f:
                ix = np.flatnonzero(f["FIBERMAP"].read_column("TARGETID") == target)
                assert len(ix) == 1
                arrays = {}
                for band in "BRZ":
                    flux = f[band + "_FLUX"][int(ix[0]) : int(ix[0]) + 1, :][0]
                    iv = f[band + "_IVAR"][int(ix[0]) : int(ix[0]) + 1, :][0]
                    mask = f[band + "_MASK"][int(ix[0]) : int(ix[0]) + 1, :][0]
                    w = f[band + "_WAVELENGTH"].read()
                    keep = (iv > 0) & (mask == 0) & np.isfinite(flux)
                    record[band + "_median_snr"] = (
                        float(np.median((flux * np.sqrt(iv))[keep]))
                        if keep.any()
                        else None
                    )
                    arrays[band] = np.array([w, flux, np.where(keep, iv, 0)])
                np.savez_compressed(out / (str(target) + ".npz"), **arrays)
            record["status"] = "measured"
            record["coadd"] = str(path / ("coadd-" + stem))
        except (OSError, ValueError, IndexError) as e:
            record.update(status="unavailable", error=str(e))
        summary.append(record)
    write_json(out / "targets.json", summary)
    print(
        "unique",
        len(refs),
        "extracted",
        sum(r["status"] == "measured" for r in summary),
    )


if __name__ == "__main__":
    main(Path(sys.argv[1]))
