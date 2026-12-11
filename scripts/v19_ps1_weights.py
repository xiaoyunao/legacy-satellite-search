"""Enlarge PS1 weight cutouts where initial maps truncate comparison apertures."""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import parse_qs, urlencode, urlsplit
import json, sys
from scripts.v19_images import save, ST


def get(p):
    root = p.parent
    if not all((root / f"ps1-{b}-native.fits").exists() for b in "gr"):
        return
    for q in json.loads(p.read_text())["products"]:
        if "-wt." not in q["name"]:
            continue
        args = {k: v[0] for k, v in parse_qs(urlsplit(q["url"]).query).items()}
        if int(args["size"]) >= 2048:
            continue
        args["size"] = 2048
        dst = root / q["name"].replace("-wt.", "-widewt.")
        if dst.exists():
            continue
        try:
            rec = save(ST + "fitscut.cgi?" + urlencode(args), dst)
            dst.with_suffix(".json").write_text(json.dumps(rec))
        except Exception as exc:
            print(root.name, str(exc), flush=True)


if __name__ == "__main__":
    p = Path(sys.argv[1])
    with ThreadPoolExecutor(5) as pool:
        list(pool.map(get, sorted((p / "pixels").glob("*/ps1.json"))))
