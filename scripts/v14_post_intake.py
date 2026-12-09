"""Seal the two binary assessment forms against the checksummed handoff and frozen templates."""

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
from zipfile import ZipFile

ROOT = Path("results/v14/human_review")
EXPECTED = {
    "review.csv": "17908c766b7b6cdbb3d75d2689221697b0dfc5697288ae4fce99127a37c7de4d",
    "closure_review.csv": "915e8f30d388464cfecc8cbeb8ae3cb0b35ff12a86c7b8440c1f606c19e30102",
}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def seal(archive, output):
    release = ROOT / "final_private/v14-final-4"
    output.mkdir(mode=0o700, parents=True, exist_ok=True)
    templates = [
        (
            release / "phase1/review.csv",
            json.loads((ROOT / "final_review_release.json").read_text())["unsigned_review_csv_sha256"],
        ),
        (
            release / "closure_20261209/closure_review.csv",
            json.loads((release / "closure_20261209/addendum_receipt.json").read_text())[
                "review_csv_sha256"
            ],
        ),
    ]
    intake = {}
    with ZipFile(archive) as z:
        root = "substructure_post_review_handoff_20261209/"
        for k, h in json.loads(z.read(root + "MANIFEST_SHA256.json")).items():
            if digest(z.read(root + k)) != h:
                raise ValueError("Changed handoff file " + k)
        for p, blank in templates:
            name = p.name
            data = z.read(root + "inputs/" + name)
            if digest(data) != EXPECTED[name] or digest(p.read_bytes()) != blank:
                raise ValueError("Template/response hash mismatch")
            rows = list(csv.DictReader(io.StringIO(data.decode("utf-8-sig"))))
            numbers = [r["number"] for r in rows]
            with p.open() as f:
                expected = [r["number"] for r in csv.DictReader(f)]
            if (
                numbers != expected
                or len(set(numbers)) != len(rows)
                or any(r["assessment"] not in ("0", "1") for r in rows)
            ):
                raise ValueError("Response fails frozen numbering or binary encoding")
            path = output / name
            if path.exists() and path.read_bytes() != data:
                raise ValueError("Conflicting previously sealed response")
            path.write_bytes(data)
            path.chmod(0o600)
            intake[name] = dict(
                filled=digest(data),
                blank=blank,
                count=len(rows),
                retained=sum(r["assessment"] == "1" for r in rows),
            )
    (output / "intake.json").write_text(
        json.dumps(dict(zip=digest(archive.read_bytes()), files=intake), indent=2)
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    ns = parser.parse_args()
    seal(ns.archive, ns.output)
