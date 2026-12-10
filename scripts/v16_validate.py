"""Check the final local object reader against its private receipt and public denominators."""

import argparse
import csv

csv.field_size_limit(16 * 1024 * 1024)
import hashlib
import json
from collections import Counter
from html.parser import HTMLParser
from pathlib import Path
from PIL import Image


class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.ids = []
        self.targets = []
        self.images = []

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if "id" in attrs:
            self.ids.append(attrs["id"])
        if tag == "a":
            self.targets.append(attrs["href"])
        if tag == "img":
            self.images.append(attrs["src"])


def validate(private, public):
    receipt = json.loads((private / "delivery_receipt.json").read_text())
    for key, name in (("master", "science_master.csv"), ("reader", "index.html")):
        assert hashlib.sha256((private / name).read_bytes()).hexdigest() == receipt[key]
    with (private / "science_master.csv").open() as f:
        rows = list(csv.DictReader(f))
    ids = {r["number"] for r in rows}
    root = Links()
    root.feed((private / "index.html").read_text())
    assert len(ids) == len(rows) and len(root.ids) == len(set(root.ids))
    assert {"obj-" + n for n in ids} == {n for n in root.ids if n.startswith("obj-")}
    assert all(t[1:] in root.ids if t.startswith("#") else (private / t).is_file() for t in root.targets)
    for path in root.images:
        with Image.open(private / path) as image:
            assert min(image.size) > 400
            image.verify()
    stats = json.loads((public / "summary.json").read_text())
    assert len(rows) == stats["master_rows"] and len(root.images) == stats["expanded_objects"]
    grades = Counter(r["assessment"] for r in rows)
    assert grades["1"] == 115 and grades["0"] == 80 and grades[""] == stats["new_ungraded"]
    assert all(r["assessment"] == "" for r in rows if r["batch"] == "inventory")
    assert sum(stats["current_seed_states"].values()) == stats["seeds"] == 22908
    assert sum(stats["all_mode_states"].values()) == stats["mode_rows_total"]
    assert sum(stats["branch_states"].values()) == stats["all_mode_states"]["branch_local_test"]
    assert stats["records_fully_disposed"] + stats["records_without_final_evidence"] == 10356
    out = dict(
        private_master_rows=len(rows),
        all_reader_anchors_verified=len(root.ids),
        all_png_decoded=len(root.images),
        archived_grade_counts={"retain": grades["1"], "reject": grades["0"]},
        master_sha256=receipt["master"],
        reader_sha256=receipt["reader"],
    )
    (public / "reader_qa.json").write_text(json.dumps(out, indent=2) + "\n")
    print(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("private", type=Path)
    parser.add_argument("public", type=Path)
    args = parser.parse_args()
    validate(args.private, args.public)
