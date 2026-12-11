"""Install measured extended grids and invalidate only products from the first grid."""

from pathlib import Path
import json, sys, shutil
from scripts.v18_objects import read, write_json


def main(out):
    first = out / "first_grid"
    ext = out / "extended"
    for f in sorted((ext / "fits").glob("*.json")):
        k = f.stem
        marker = first / (k + ".adopted")
        if marker.exists():
            continue
        old = read(out / "fits" / f.name)
        new = read(f)
        assert old["aliases"] == new["aliases"] and old["scan_hash"] == new["scan_hash"]
        assert old["high_members_in_aperture"] == new["high_members_in_aperture"]
        for name, fn in [
            ("stars", k + ".npz"),
            ("fits", f.name),
            ("motion", k + ".npz"),
            ("motion", f.name),
            ("objects", f.name),
        ]:
            src = out / name / fn
            dest = first / name / fn
            dest.parent.mkdir(exist_ok=True, parents=True)
            if src.exists() and not dest.exists():
                src.rename(dest)
        for src in (out / "phot").glob(k + "-*.json"):
            dest = first / "phot" / src.name
            dest.parent.mkdir(exist_ok=True)
            if not dest.exists():
                src.rename(dest)
        for name, fn in [("stars", k + ".npz"), ("fits", f.name)]:
            shutil.copyfile(ext / name / fn, out / name / fn)
        marker.touch()
    print("adopted", len(list(first.glob("*.adopted"))))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
