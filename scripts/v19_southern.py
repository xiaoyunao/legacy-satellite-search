"""Retrieve SkyMapper data at the fixed southern contributor test position."""

import csv, io, json, gzip, sys
from pathlib import Path
from urllib.parse import urlencode
from scripts.v19_images import fetch, save


def main(out):
    group = json.loads((out / "mapping.json").read_text())["DR11-C049"]
    folder = out / "pixels/DR11-C049"
    pars = dict(RA=group["ra"], DEC=group["dec"], SR=0.05, VERB=3, RESPONSEFORMAT="CSV")
    for url in (
        "https://skymapper.anu.edu.au/sm-cone/public/query?",
        "https://api.skymapper.nci.org.au/public/cone/dr4/query?",
    ):
        try:
            body = fetch(url + urlencode(pars), 5000000)
            rows = list(csv.DictReader(io.StringIO(body.decode())))
            if not rows or "g_psf" not in rows[0]:
                raise ValueError("missing SkyMapper PSF magnitudes")
            with gzip.open(folder / "smss.csv.gz", "wb") as f:
                f.write(body)
            break
        except Exception as e:
            print(str(e), flush=True)
    outdata = {}
    try:
        p = dict(
            POS=f"{group['ra']},{group['dec']}",
            SIZE=".08",
            BAND="g,r",
            INTERSECT="COVERS",
            FORMAT="image/fits",
            RESPONSEFORMAT="CSV",
            VERB=3,
        )
        url = "https://api.skymapper.nci.org.au/public/siap/dr4/query?" + urlencode(p)
        data = list(csv.DictReader(io.StringIO(fetch(url, 1000000).decode())))
        outdata["metadata"] = data
        for b in "gr":
            opts = [r for r in data if any(str(v).strip() == b for v in r.values())]
            opts.sort(
                key=lambda r: float(r["exptime"])
                / max(0.5, float(r["mean_fwhm"])) ** 2,
                reverse=True,
            )
            for j, r in enumerate(opts[:3]):
                try:
                    src = r.get("get_fits") or r.get("get_image")
                    if src:
                        outdata[b] = save(
                            src, folder / f"smss-{b}-{r['unique_image_id']}.fits.gz"
                        )
                        break
                except Exception as e:
                    print(str(e), flush=True)
    except Exception as e:
        outdata["error"] = str(e)
    (folder / "smss.json").write_text(json.dumps(outdata))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
