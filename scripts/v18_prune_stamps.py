"""Remove redundant old scratch cutouts after verifying the complete private archive."""

import argparse
import hashlib
from pathlib import Path
import tarfile

from ls_satsearch.run import sha, write_json
from scripts.v14_post_review import DATA
from scripts.v17_catalog import ARCHIVE


def main(out, remove):
    root = DATA / "runs/v14/one_result_20261210"
    manifest = ARCHIVE / "native_stamps.sha256"
    expected = {
        name: digest
        for digest, name in (
            s.split("  ", 1) for s in manifest.read_text().splitlines()
        )
    }
    paths = []
    seen = set()
    with tarfile.open(ARCHIVE / "native_stamps.tar", "r|") as f:
        for item in f:
            name = Path(item.name)
            if (
                name.is_absolute()
                or ".." in name.parts
                or name.parent.name not in ("images", "z")
                or name.suffix != ".npz"
            ):
                raise ValueError(f"Unexpected archive member {name}")
            if not item.isfile() or item.name in seen:
                raise ValueError(f"Unexpected archive entry type or duplicate {name}")
            assert (
                hashlib.sha256(f.extractfile(item).read()).hexdigest()
                == expected[item.name]
            )
            seen.add(item.name)
            scratch = root / name
            if scratch.is_file() and not scratch.is_symlink():
                assert scratch.resolve().is_relative_to(root.resolve())
                if sha(scratch) == expected[item.name]:
                    paths.append(
                        (
                            scratch,
                            scratch.stat().st_blocks * 512,
                            scratch.stat().st_size,
                        )
                    )
    assert seen == expected.keys() and len(seen) == 51260
    out.mkdir(exist_ok=True, parents=True)
    (out / "redundant_stamp_paths.txt").write_text(
        "".join(str(p.relative_to(root)) + "\n" for p, _, _ in paths)
    )
    if remove:
        for p, _, _ in paths:
            p.unlink()
    write_json(
        out / "stamp_prune_receipt.json",
        dict(
            archive_manifest_sha256=sha(manifest),
            archive_entries_verified=len(seen),
            identical_scratch_copies=len(paths),
            removed_scratch_copies=len(paths) if remove else 0,
            allocated_bytes_released=sum(x[1] for x in paths) if remove else 0,
            logical_bytes_released=sum(x[2] for x in paths) if remove else 0,
        ),
    )
    print(out / "stamp_prune_receipt.json", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--remove", action="store_true")
    main(**vars(p.parse_args()))
