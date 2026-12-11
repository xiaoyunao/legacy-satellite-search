"""Relocate closed November project batch logs from HOME, retaining their paths."""

import os
import shutil
import sys
from datetime import datetime, timezone
from pathlib import Path
from scripts.v18_objects import write_json
from scripts.v19_inventory import PREV
from scripts.v19_storage import digest


def run(out):
    root = Path.home() / "projects/legacy-satellite-search"
    target = PREV.parent / "execution_logs_202611"
    target.mkdir(exist_ok=True, mode=0o700)
    cutoff = datetime(2026, 12, 1, tzinfo=timezone.utc).timestamp()
    records = []
    for folder in [root / "logs", *(root / "revisions").glob("*/logs")]:
        if folder.is_symlink():
            continue
        for file in sorted(folder.glob("ls*.log")):
            if file.is_symlink() or not file.is_file():
                continue
            st = file.stat()
            if st.st_size < 65536 or st.st_mtime >= cutoff or st.st_nlink != 1:
                continue
            relative = file.relative_to(root)
            dest = target / relative
            dest.parent.mkdir(parents=True, exist_ok=True, mode=0o700)
            if not dest.exists():
                staged = dest.with_name(dest.name + ".part")
                shutil.copyfile(file, staged)
                os.chmod(staged, 0o600)
                staged.replace(dest)
            h = digest(file)
            after = file.stat()
            if digest(dest) != h or (
                after.st_mtime_ns,
                after.st_ino,
                after.st_size,
            ) != (st.st_mtime_ns, st.st_ino, st.st_size):
                continue
            link = file.with_suffix(".log.relocating")
            link.symlink_to(dest)
            link.replace(file)
            records.append(
                dict(
                    path=str(relative),
                    bytes=st.st_size,
                    allocated=st.st_blocks * 512,
                    sha256=h,
                )
            )
    if records:
        write_json(
            out / "home_log_storage.json",
            dict(files=records, reclaimed_bytes=sum(r["allocated"] for r in records)),
        )
    print(len(records), sum(r["allocated"] for r in records), flush=True)


if __name__ == "__main__":
    run(Path(sys.argv[1]))
