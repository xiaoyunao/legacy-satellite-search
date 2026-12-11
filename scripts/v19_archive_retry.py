"""Retrieve compressed native PS1 bitmaps and exact CFHT g/r products."""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import parse_qs, urlsplit, urlencode
import hashlib, gzip, json, csv, io, sys
from scripts.v19_images import fetch, CAD, save


def fetch_field(job):
    folder, cid, g = job
    for band, key in (("g", "cadc"), ("r", "cadcr")):
        dest = folder / ("ps1-" + band + "-native.fits")
        receipt = folder / "ps1.json"
        if receipt.exists() and not dest.exists():
            mask = next(
                (
                    q
                    for q in json.loads(receipt.read_text())["products"]
                    if q["name"] == "ps1-" + band + "-mask.fits.gz"
                ),
                None,
            )
            if mask:
                url = (
                    "https://ps1images.stsci.edu"
                    + parse_qs(urlsplit(mask["url"]).query)["red"][0]
                )
                try:
                    content = fetch(url, 15000000)
                    if not content.startswith(b"SIMPLE  ="):
                        raise ValueError("not FITS")
                    dest.write_bytes(content)
                    dest.with_suffix(".json").write_text(
                        json.dumps(
                            dict(url=url, sha256=hashlib.sha256(content).hexdigest())
                        )
                    )
                except Exception as exc:
                    print(cid, band, str(exc), flush=True)
        old = folder / (key + ".json")
        update = folder / (key + "-exact.json")
        if update.exists():
            continue
        query = f"""SELECT TOP 12 O.collection,P.productID,P.energy_bandpassName,A.uri,P.time_exposure FROM caom2.Observation O JOIN caom2.Plane P ON O.obsID=P.obsID JOIN caom2.Artifact A ON A.planeID=P.planeID WHERE INTERSECTS(CIRCLE('ICRS',{g['ra']},{g['dec']},0.001),P.position_bounds)=1 AND O.collection IN ('CFHTMEGAPIPE','CFHT','CFHTTERAPIX','SUBARU') AND P.calibrationLevel>=2 AND P.dataProductType='image' AND A.productType='science' AND (LOWER(P.energy_bandpassName) LIKE '{band}.%' OR LOWER(P.energy_bandpassName)='{band}' OR LOWER(P.energy_bandpassName) LIKE 'hsc-{band}%') ORDER BY P.time_exposure DESC"""
        rec = dict(products=[], errors=[])
        try:
            url = CAD.replace("caom2ops/", "argus/sync?") + urlencode(
                dict(LANG="ADQL", REQUEST="doQuery", FORMAT="csv", QUERY=query)
            )
            rows = list(csv.DictReader(io.StringIO(fetch(url, 40000).decode())))
            rec["metadata"] = rows
            for j, r in enumerate(rows[:3]):
                try:
                    url = (
                        CAD
                        + "sync?"
                        + urlencode(
                            dict(ID=r["uri"], CIRCLE=f"{g['ra']} {g['dec']} 0.05")
                        )
                    )
                    rec["products"].append(
                        save(url, folder / f"exact-{band}-{j}.fits.gz")
                    )
                    break
                except Exception as exc:
                    rec["errors"].append(str(exc))
        except Exception as exc:
            rec["errors"].append(str(exc))
        update.write_text(json.dumps(rec))


if __name__ == "__main__":
    d = Path(sys.argv[1])
    g = json.loads((d / "mapping.json").read_text())
    order = sorted(
        g,
        key=lambda k: k
        not in {
            "DR11-C096",
            "DR11-C104",
            "DR11-C049",
            "DR11-C127",
            "DR11-C115",
            "DR11-C022",
        },
    )
    with ThreadPoolExecutor(6) as pool:
        list(pool.map(fetch_field, [(d / "pixels" / k, k, g[k]) for k in order]))
