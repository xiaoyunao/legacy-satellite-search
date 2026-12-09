"""Render only newly actionable units in the established two-scale release style."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import sys

# The science environment and the previously adopted PDF environment share Python 3.13.
# Append the latter only for pure-Python PDF dependencies.
if os.getenv("LS_POST_PDF_SITE"):
    sys.path.append(os.environ["LS_POST_PDF_SITE"])
from matplotlib import get_data_path
from scripts.v14_double_pdf import make_pdf, verify_pdf
from scripts.v14_double_review import render_mode, STYLES
from scripts.v14_post_photometry import local_data
from scripts.v14_post_review import OUT, read, verify
from ls_satsearch.run import write_csv, write_json


def render(arg):
    dest, row = arg
    m = row["mode"]
    num = row["number"]
    target = dest / num
    verify(Path(row["member"]), row["member_hash"])
    verify(Path(row["scan"]), row["scan_hash"])
    half = 46 + max(6 * float(m["fit_rh_arcmin"]), 7)
    receipt = render_mode(target, local_data(row, half), m, Path(row["member"]), tuple(STYLES))
    assert receipt["membership_integrity"]["verified"]
    return dict(
        label="Candidate " + num,
        alias=num,
        dm=receipt["dm"],
        rh=receipt["rh_arcmin"],
        ts=receipt["C_ts"],
        images=[dict(path=str(target / (k + ".png"))) for k in STYLES],
    ), dict(number=num, scan=row["scan_hash"], membership=row["member_hash"], receipt=receipt)


if __name__ == "__main__":
    ids = read(OUT / "new_review_ids.json")
    rows = {r["number"]: r for r in read(OUT / "screen.private.json")}
    if ids:
        dest = OUT / "additional_review.pdf"
        with TemporaryDirectory(dir=OUT) as td, ProcessPoolExecutor(2) as pool:
            pages, checks = zip(*pool.map(render, [(Path(td), rows[k]) for k in ids]))
            make_pdf(dest, pages, Path(get_data_path()) / "fonts/ttf/DejaVuSans.ttf")
            proof = verify_pdf(dest, pages)
        write_json(OUT / "additional_receipt.private.json", dict(proof=proof, sources=checks))
        write_csv(OUT / "additional_review.csv", [dict(number=k, assessment="", notes="") for k in ids])
