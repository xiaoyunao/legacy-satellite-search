"""Bounded native support images and archive cutouts for fixed source positions."""

import csv, gzip, hashlib, io, json, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urlencode, urlsplit
from urllib.request import urlopen, Request
from xml.etree import ElementTree as ET

ST = "https://ps1images.stsci.edu/cgi-bin/"
SIA = "https://datalab.noirlab.edu/sia/delve_dr3"
CAD = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/"


def fetch(u, limit):
    with urlopen(
        Request(u, headers={"User-Agent": "DR11 fixed-location imaging analysis"}),
        timeout=25,
    ) as h:
        data = h.read(limit + 1)
    if len(data) > limit:
        raise ValueError("product larger than cutout limit")
    return data


def vot(data):
    root = ET.fromstring(data)
    for table in root.iter():
        if table.tag.rsplit("}", 1)[-1] != "TABLE":
            continue
        cols = [x.get("name") for x in table if x.tag.rsplit("}", 1)[-1] == "FIELD"]
        for row in table.iter():
            if row.tag.rsplit("}", 1)[-1] == "TR":
                yield dict(zip(cols, [x.text or "" for x in row]))


def save(url, dest):
    data = fetch(url, 20_000_000)
    if not data.startswith(b"SIMPLE  ="):
        raise ValueError("invalid FITS cutout response")
    with gzip.open(dest, "wb", compresslevel=1) as stream:
        stream.write(data)
    return dict(
        name=dest.name,
        bytes=len(data),
        sha256=hashlib.sha256(data).hexdigest(),
        url=url,
    )


def one(task):
    root, cid, g, arm = task
    folder = root / "pixels" / cid
    folder.mkdir(exist_ok=True, parents=True)
    receipt = folder / (arm + ".json")
    if receipt.is_file():
        return
    ra, dec = g["ra"], g["dec"]
    priority = bool(
        set(g["aliases"])
        & {
            "65",
            "80",
            "22",
            "N088",
            "N100",
            "S10",
            "S19",
            "90",
            "113",
            "83",
            "B463257079f93",
            "B6bb5fc0881e5",
        }
    )
    out = dict(products=[], errors=[])
    try:
        if arm == "ps1":
            if dec < -30.3:
                raise ValueError("outside PS1 sky")
            listing = (
                fetch(
                    ST
                    + "ps1filenames.py?"
                    + urlencode(
                        dict(ra=ra, dec=dec, filters="gr", type="stack.wt,stack.mask")
                    ),
                    500000,
                )
                .decode()
                .splitlines()
            )
            lines = [line.split() for line in listing if line.strip()]
            rows = [dict(zip(lines[0], line)) for line in lines[1:]]
            cells = {}
            for r in rows:
                kind = "mask" if ".mask." in r["filename"] else "wt"
                cells.setdefault((r["projcell"], r["subcell"]), {})[
                    r["filter"], kind
                ] = r["filename"]
            cell = next((b for b in cells.values() if len(b) == 4), {})
            out["cells"] = len(cells)
            # Native joint-support map. High information cases receive a larger control region.
            for (band, kind), name in sorted(cell.items()):
                url = (
                    ST
                    + "fitscut.cgi?"
                    + urlencode(
                        dict(
                            ra=ra,
                            dec=dec,
                            size=2048 if priority else 900,
                            format="fits",
                            red=name,
                        )
                    )
                )
                out["products"].append(save(url, folder / f"ps1-{band}-{kind}.fits.gz"))
        elif arm == "delve":
            side = 0.090 if priority else 0.035
            records = list(
                vot(
                    fetch(
                        SIA
                        + "?"
                        + urlencode(
                            dict(POS=f"{ra},{dec}", SIZE=str(side), FORMAT="image/fits")
                        ),
                        4000000,
                    )
                )
            )
            tiles = {}
            for r in records:
                url = r.get("access_url", "")
                if (
                    r.get("proctype") == "Stack"
                    and r.get("obs_bandpass") in ("g", "r")
                    and urlsplit(url).hostname == "datalab.noirlab.edu"
                ):
                    from urllib.parse import parse_qs

                    ref = parse_qs(urlsplit(url).query).get("siaRef", [""])[0]
                    tiles.setdefault(ref.rsplit("_", 1)[0], {})[
                        r["obs_bandpass"], r["prodtype"]
                    ] = url
            out["tiles"] = len(tiles)
            tile = next(
                (
                    b
                    for b in tiles.values()
                    if all(
                        (s, k) in b for s in "gr" for k in ("image", "mask", "weight")
                    )
                ),
                {},
            )
            for (band, kind), url in sorted(tile.items()):
                if kind in ("mask", "weight") or priority:
                    out["products"].append(
                        save(url, folder / f"delve-{band}-{kind}.fits.gz")
                    )
        elif arm in ("cadc", "cadcr"):
            # Find calibrated science artifacts directly, then use the public SODA cutout.
            query = f"""SELECT TOP 8 O.collection,P.productID,P.energy_bandpassName,A.uri,P.time_exposure FROM caom2.Observation O JOIN caom2.Plane P ON O.obsID=P.obsID JOIN caom2.Artifact A ON A.planeID=P.planeID WHERE INTERSECTS(CIRCLE('ICRS',{ra},{dec},0.002),P.position_bounds)=1 AND O.collection IN ('CFHT','CFHTMEGAPIPE','CFHTTERAPIX','SUBARU','HST','HSTHLA') AND P.calibrationLevel>=2 AND P.dataProductType='image' AND A.productType='science' AND P.energy_bounds_lower<5.1e-7 AND P.energy_bounds_upper>4.65e-7 ORDER BY P.time_exposure DESC"""
            if arm == "cadcr":
                query = query.replace("5.1e-7", "6.7e-7").replace("4.65e-7", "6.0e-7")
            band = "r" if arm == "cadcr" else "g"
            url = CAD.replace("caom2ops/", "argus/sync?") + urlencode(
                dict(LANG="ADQL", REQUEST="doQuery", FORMAT="csv", QUERY=query)
            )
            rows = list(csv.DictReader(io.StringIO(fetch(url, 150000).decode())))
            out["metadata"] = rows
            for j, r in enumerate(rows[:2]):
                try:
                    url = (
                        CAD
                        + "sync?"
                        + urlencode(dict(ID=r["uri"], CIRCLE=f"{ra} {dec} 0.025"))
                    )
                    out["products"].append(
                        save(url, folder / f"cadc-{band}-{j}.fits.gz")
                    )
                    break
                except Exception as e:
                    out["errors"].append(str(e))
    except Exception as e:
        out["errors"].append(str(e))
    receipt.write_text(json.dumps(out))


if __name__ == "__main__":
    root = Path(sys.argv[1])
    groups = json.loads((root / "mapping.json").read_text())
    order = sorted(
        groups,
        key=lambda k: not bool(
            set(groups[k]["aliases"])
            & {"N088", "N100", "B6bb5fc0881e5", "22", "S19", "S10", "90", "80", "65"}
        ),
    )
    with ThreadPoolExecutor(6) as pool:
        list(
            pool.map(
                one, [(root, k, groups[k], a) for k in order for a in sys.argv[2:]]
            )
        )
