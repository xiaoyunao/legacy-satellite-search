"""Check review members against original gr cutouts and regenerate the sealed reader navigation."""

import argparse
import hashlib
import json
import tarfile
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from ls_satsearch.run import sha, write_json
from scripts.v17_catalog import ARCHIVE, archive_path, panel, read
from scripts.v16_delivery import reader
from scripts.v17_verify import ReviewLinks, check


def verify(root, output):
    rows, seal = check(root, root / "public_summary.json")
    expected_ids = seal["ids"]
    with TemporaryDirectory(dir=root.parent) as tmp:
        tmp = Path(tmp)
        (tmp / "figures").symlink_to(root / "figures")
        reader(tmp, rows, [], release_panel=panel(expected_ids, seal))
        parser = ReviewLinks()
        parser.feed((tmp / "index.html").read_text())
        assert parser.review == expected_ids

    stamp_hashes = {
        name: h
        for h, name in (
            l.split("  ", 1)
            for l in (ARCHIVE / "native_stamps.sha256").read_text().splitlines()
        )
    }
    needed = set()
    source_count = 0
    original = {r["number"]: r for r in rows}
    for n in expected_ids:
        r = original[n]
        b = r["primary_characterization_mode"]
        ev = read(ARCHIVE / "evidence" / (b + ".json"))
        members = archive_path(ev["source"]) / "members" / (b + ".npz")
        assert sha(members) == r["profile_member_hash"]
        assert sha(root / "figures" / (n + ".png")) == sha(
            archive_path(ev["source"]) / "cards" / (b + ".png")
        )
        for directory, path in (
            (
                ARCHIVE / "branches",
                ARCHIVE / "input_members" / (r["membership_hash"] + ".npz"),
            ),
            (archive_path(ev["source"]), members),
        ):
            with np.load(path) as data:
                ids = set(map(tuple, data["source_ids"]))
            image = read(directory / "images" / (b + ".json"))
            assert image["number"] == b and image["sources"]
            for star in image["sources"]:
                sid = tuple(star["id"])
                assert sid in ids
                source_count += 1
                for band in "gr":
                    # Initial triage stored measured band diagnostics. Profile fits saved pixels too.
                    if star.get(band) and directory != ARCHIVE / "branches":
                        filename = f"{b}-{sid[1]}-{sid[2]}-{band}.npz"
                        name = str(
                            (directory / "images" / filename).relative_to(ARCHIVE)
                        )
                        assert name in stamp_hashes, name
                        needed.add(name)
    checked = set()
    with tarfile.open(ARCHIVE / "native_stamps.tar", "r|") as tar:
        for info in tar:
            if info.name in needed:
                assert (
                    hashlib.sha256(tar.extractfile(info).read()).hexdigest()
                    == stamp_hashes[info.name]
                )
                checked.add(info.name)
    assert checked == needed and checked
    v = dict(
        release=seal["release"],
        manifest_sha256=sha(root / "manifest.json"),
        regenerated_review_ids_equal=True,
        source_ids_verified=source_count,
        selected_native_stamps_verified=len(checked),
        review_positions=len(expected_ids),
    )
    write_json(output, v)
    print(json.dumps(v))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    verify(args.root, args.output)
