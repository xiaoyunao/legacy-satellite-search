"""Validate private object/label bindings and package the compiled manuscript."""

import csv
import hashlib
import json
import shutil
import sys
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED

from pypdf import PdfReader


def rows(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def package(root):
    source = root / "source"
    evidence = root / "evidence"
    previous = next(root.parent.glob("post_review_analysis_*/science_master.csv"))
    labels = rows(previous)
    assert sum(a["assessment"] in ("1", "0") for a in labels) == 243
    kept = {
        a["number"]
        for a in labels
        if a["assessment"] == "1" and a["science_state"] != "known_positive_control"
    }
    mapping = json.loads((evidence / "mapping.json").read_bytes())
    pages = {
        a["number"]: f"F{i:02d}"
        for i, a in enumerate(rows(evidence / "final_pages.csv"), 1)
    }
    cat = rows(root / "candidates.csv")
    assert len(cat) == len(mapping) == 139 and len(pages) == 48
    ids = [r["id"] for r in cat]
    ra = [float(r["ra_deg"]) for r in cat]
    assert len(set(ids)) == 139 and ra == sorted(ra)
    aliases = []
    for r in cat:
        group = mapping[r["id"]]
        assert (
            abs(float(r["ra_deg"]) - group["ra"]) < 1e-7
            and abs(float(r["dec_deg"]) - group["dec"]) < 1e-7
        )
        assert r["review_aliases"].split("|") == [
            pages.get(a, a) for a in group["aliases"]
        ]
        aliases.extend(group["aliases"])
    assert len(aliases) == len(kept) == 161 and set(aliases) == kept
    grid = json.loads((evidence / "final_grid.json").read_bytes())
    assert set(grid) == set(ids)
    pdf = root / "DR11_candidate_confirmation.pdf"
    shutil.copyfile(source / "dr11.pdf", pdf)
    doc = PdfReader(pdf)
    texts = [p.extract_text() for p in doc.pages]
    assert all(t.strip() for t in texts)
    full = "\n".join(texts).replace(" ", "").replace("−", "-").replace("‐", "-")
    assert all(k in full for k in ids)
    files = [
        pdf,
        root / "candidates.csv",
        *sorted(source.glob("*.tex")),
        source / "references.bib",
        *sorted((source / "figures").glob("*.pdf")),
    ]
    zp = root / "DR11_candidate_confirmation_20261211.zip"
    temp = zp.with_suffix(".zip.part")
    with ZipFile(temp, "w", ZIP_DEFLATED) as z:
        for f in files:
            z.write(f, f.relative_to(root))
        z.writestr(
            "source/BUILD.txt",
            "Run tectonic dr11.tex from this directory. The figures and the object appendix are already generated.\n",
        )
    with ZipFile(temp) as z:
        assert z.testzip() is None
        for f in files:
            assert hashlib.sha256(
                z.read(str(f.relative_to(root)))
            ).hexdigest() == digest(f)
    temp.replace(zp)
    print(
        json.dumps(
            dict(
                rows=len(cat),
                aliases=len(aliases),
                frozen_assessments=243,
                columns=len(cat[0]),
                pages=len(doc.pages),
                scientific_figures=len(list((source / "figures").glob("*.pdf"))),
                zip_members=len(files) + 1,
                zip_sha256=digest(zp),
                pdf_sha256=digest(pdf),
                csv_sha256=digest(root / "candidates.csv"),
                common_contributors_outside=sum(
                    x["missing_verified_contributors"] for x in grid.values()
                ),
                extended_grids=sum(x["extended"] for x in grid.values()),
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    package(Path(sys.argv[1]))
