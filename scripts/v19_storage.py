"""Reclaim exclusively byte-identical retired scratch products present in the sealed archive."""

import hashlib, json, os, sys
from pathlib import Path
from scripts.v19_inventory import PREV
from scripts.v18_objects import write_json


def digest(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def main(out):
    root = out.parent / "post_review_analysis_20261210"
    target = PREV / "evidence"
    ledger = []
    for name in ("members", "bands", "objects", "external", "replay"):
        for f in (root / name).glob("*"):
            a = target / name / f.name
            if (
                f.is_symlink()
                or not f.is_file()
                or not a.is_file()
                or a.is_symlink()
                or a.samefile(f)
            ):
                continue
            before = f.stat()
            if before.st_size != a.stat().st_size:
                continue
            h = digest(a)
            after_hash = digest(f)
            after = f.stat()
            if after_hash != h or (after.st_ino, after.st_size, after.st_mtime_ns) != (
                before.st_ino,
                before.st_size,
                before.st_mtime_ns,
            ):
                continue
            ledger.append(
                dict(path=str(f), archive=str(a), bytes=before.st_size, sha256=h)
            )
    proof = out / "cleanup.json"
    if proof.exists() and json.loads(proof.read_bytes()).get("bytes_reclaimed", 0) > 0:
        return
    write_json(proof, dict(files=ledger, unlinked=False))
    for rec in ledger:
        Path(rec["path"]).unlink()
    write_json(
        proof,
        dict(
            files=ledger, unlinked=True, bytes_reclaimed=sum(r["bytes"] for r in ledger)
        ),
    )


if __name__ == "__main__":
    main(Path(sys.argv[1]))
