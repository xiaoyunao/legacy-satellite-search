"""Transfer only bounded public catalogue cones, archive responses and gr support cutouts."""

from concurrent.futures import ThreadPoolExecutor
import csv, hashlib, io, json, math, os, sys
from pathlib import Path
import urllib.request
import urllib.parse

PS = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/stack.csv"
SD = "https://skyserver.sdss.org/dr18/SkyServerWS/SearchTools/SqlSearch"
ST = "https://ps1images.stsci.edu/cgi-bin/"
PSCOL = "objID,raStack,decStack,gPSFMag,gPSFMagErr,rPSFMag,rPSFMagErr,iPSFMag,iKronMag,primaryDetection"
SDCOL = "p.objid,p.ra,p.dec,p.psfMag_g-p.extinction_g AS g0,p.psfMag_r-p.extinction_r AS r0,p.psfMagErr_g,p.psfMagErr_r"


def get(url, params):
    request = urllib.request.Request(
        url + "?" + urllib.parse.urlencode(params),
        headers={"User-Agent": "DR11 science catalogue research/1.0"},
    )
    with urllib.request.urlopen(request, timeout=22) as response:
        return response.read()


def table(url, params, required):
    data = get(url, params)
    text = data.decode("utf-8-sig")
    rows = csv.DictReader(x for x in text.splitlines() if not x.startswith("#"))
    if not required.issubset(rows.fieldnames or []):
        raise ValueError(text[:120])
    return list(rows), hashlib.sha256(data).hexdigest()


def download(task):
    cid, g, service, out = task
    dest = out / (cid + "-" + service + ".json")
    if dest.exists():
        return
    old = out.parent / "transfer" / dest.name
    if (
        old != dest
        and old.exists()
        and json.loads(old.read_text()).get("status") == "returned"
    ):
        return
    ra, dec = g["ra"], g["dec"]
    radius = 9.0
    outdata = dict(service=service, center=[ra, dec], radius_arcmin=radius)
    try:
        if service == "ps1":
            if dec < -30.3:
                raise ValueError("outside footprint")
            rows = []
            hashes = []
            for page in range(1, 13):
                block, h = table(
                    PS,
                    dict(
                        ra=ra,
                        dec=dec,
                        radius=radius / 60,
                        pagesize=5000,
                        page=page,
                        columns="[" + PSCOL + "]",
                        **{"primaryDetection": 1},
                    ),
                    {"objID", "raStack"},
                )
                hashes.append(h)
                rows.extend(block)
                if len(block) < 5000:
                    break
            else:
                raise ValueError("12-page cap")
            if len(hashes) != len(set(hashes)):
                raise ValueError("repeated response page")
            rows = [r for r in rows if r["primaryDetection"] in ("1", "True", "true")]
            rows = list({r["objID"]: r for r in rows}.values())
            outdata.update(rows=rows, hashes=hashes)
        elif service == "sdss":
            if dec < -25:
                raise ValueError("outside declination range")
            q = f"SELECT TOP 24001 {SDCOL} FROM PhotoPrimary p JOIN dbo.fGetNearbyObjEq({ra},{dec},{radius}) n ON p.objid=n.objid WHERE p.type=6 AND p.clean=1 AND p.psfMagErr_g BETWEEN 0.001 AND 0.22 AND p.psfMagErr_r BETWEEN 0.001 AND 0.22"
            rows, h = table(SD, dict(cmd=q, format="csv"), {"ra", "g0"})
            if len(rows) == 24001:
                raise ValueError("24001-row cap")
            outdata.update(rows=rows, hashes=[h])
        elif service == "cadc":
            query = f"SELECT TOP 301 obs_collection,obs_id,instrument_name,em_min,em_max,s_fov,t_exptime,access_url FROM ivoa.ObsCore WHERE INTERSECTS(s_region,CIRCLE('ICRS',{ra},{dec},0.01))=1 AND dataproduct_type='image' AND obs_collection IN ('CFHT','CFHTMEGAPIPE','CFHTTERAPIX','HSC','SUBARU','HST','MegaPipe') AND calib_level>=2 AND em_min<5.3e-7 AND em_max>4.4e-7"
            errors = []
            for url in (
                "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync",
                "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/regtap/sync",
            ):
                try:
                    rows, h = table(
                        url,
                        dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query),
                        {"obs_id", "obs_collection"},
                    )
                    break
                except Exception as e:
                    errors.append(str(e)[:130])
            else:
                raise ValueError(errors)
            outdata.update(rows=rows, hashes=[h], truncated=len(rows) == 301)
        elif service == "delve":
            q = f"select top 20001 ra,dec,mag_psf_g,mag_psf_r,magerr_psf_g,magerr_psf_r,extended_class_g from delve_dr2.objects where q3c_radial_query(ra,dec,{ra},{dec},{radius/60})"
            q = (
                q.replace("extended_class_g", "extended_class_g")
                .replace("select top 20001", "select")
                .replace("q3c_radial_query", "q3c_radial_query")
                + " limit 20001"
            )
            pars = urllib.parse.urlencode(dict(sql=q, ofmt="csv", **{"async": "False"}))
            req = urllib.request.Request(
                "https://datalab.noirlab.edu/query/query?" + pars,
                headers={"X-DL-AuthToken": "anonymous.0.0.anon_access"},
            )
            with urllib.request.urlopen(req, timeout=20) as resp:
                content = resp.read()
            data = csv.DictReader(io.StringIO(content.decode()))
            if "mag_psf_g" not in (data.fieldnames or []):
                raise ValueError(content[:160])
            rows = list(data)
            h = hashlib.sha256(content).hexdigest()
            outdata.update(rows=rows, hashes=[h], truncated=len(rows) == 20001)
        outdata["status"] = "returned"
    except Exception as e:
        outdata.update(status="unavailable", reason=str(e)[:220])
    import gzip

    rows = outdata.pop("rows", None)
    if rows is not None:
        with gzip.open(dest.with_suffix(".json.gz"), "wt") as f:
            json.dump(rows, f)
        outdata["count"] = len(rows)
    dest.write_text(json.dumps(outdata))
    return cid, service, outdata["status"]


if __name__ == "__main__":
    root = Path(sys.argv[1])
    out = root / os.environ.get("LS_TRANSFER_DIR", "transfer")
    out.mkdir(exist_ok=True)
    groups = json.loads((root / "mapping.json").read_text())
    services = sys.argv[2:] or ["ps1", "sdss", "cadc", "delve"]
    with ThreadPoolExecutor(6) as pool:
        for rec in pool.map(
            download, [(k, g, s, out) for k, g in groups.items() for s in services]
        ):
            if rec:
                print(*rec, flush=True)
