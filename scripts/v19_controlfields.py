"""Apply independent-catalogue statistics to preselected negative/positive controls."""

from pathlib import Path
import sys
from scripts.v18_objects import read, read_csv, write_json
from scripts.v19_inventory import MASTER
from scripts.v19_phot import measure


def main(out, op):
    cal = out / "controlfields"
    cal.mkdir(exist_ok=True)
    rows = {r["number"]: r for r in read_csv(MASTER)}
    groups = {}
    for f in (out / "fits").glob("control-*.json"):
        k = f.stem
        n = k[8:]
        r = rows[n]
        groups[k] = dict(
            ra=float(r["ra_deg"]), dec=float(r["dec_deg"]), aliases=[n], anchor=n
        )
    for nm in ("stars", "fits", "native"):
        if not (cal / nm).exists():
            (cal / nm).symlink_to(out / nm)
    write_json(cal / "mapping.json", groups)
    if op == "init":
        return
    records = {}
    for k, g in groups.items():
        records[k] = {}
        for arm in ("ps1", "sdss", "delve"):
            try:
                records[k][arm] = measure(cal, k, g, rows[g["anchor"]], arm)
            except Exception as e:
                records[k][arm] = dict(status="unavailable", reason=repr(e))
    write_json(out / "checks" / "external_controls.json", records)


if __name__ == "__main__":
    main(Path(sys.argv[1]), sys.argv[2])
