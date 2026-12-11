"""Evaluate alternative populations on one selected native catalogue per sky position."""

from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
import os, sys
import numpy as np
from scripts.v19_inventory import MASTER, PREV
from scripts.v18_objects import (
    archive_binding,
    ARCHIVE,
    MIGRATION,
    PAST,
    DATA,
    read,
    read_csv,
    write_json,
)
from scripts.v18_inference import process
from scripts import v14_post_photometry as phot
from ls_satsearch.run import field_cache
from ls_satsearch.data import select


def one(task):
    cid, aliases, bind, out, *bounds = task
    out = Path(out)
    result = out / "fits" / (cid + ".json")
    if result.is_file():
        return cid, "cached"
    row = dict(aliases[0])
    # Use the median archived angular scale to define the common aperture.
    row["radius_arcmin"] = float(np.median([float(r["rh_arcmin"]) for r in aliases]))
    modes = [float(r["dm"]) for r in aliases]
    import json

    for r in aliases:
        modes.extend(
            float(v[0]) for v in json.loads(r["alternative_C_dm_rh_TS"] or "[]")
        )
        modes.extend(
            float(v["dm"])
            for v in json.loads(r["registered_unit_modes"] or "[]")
            if v.get("dm")
        )
        if r["profile_dm"]:
            modes.append(float(r["profile_dm"]))
    low = min(15.0, np.floor(min(modes) - 1))
    high = max(21.5, np.ceil(max(modes) + 1))
    if bounds:
        low, high, expand = bounds[0]
    else:
        expand = False
    nodes = np.arange(low, high + 0.01, 0.25)

    def fit():
        return process(
            row, bind, ARCHIVE, MIGRATION, common_grid=nodes, expand_radius=expand
        )

    try:
        try:
            obj, stars = fit()
        except FileNotFoundError as error:
            if "catalog.npy" not in str(error):
                raise
            scan = read(bind["scan"])
            with TemporaryDirectory(dir=out) as tmp:
                stage = Path(tmp)
                (stage / "resources").symlink_to(DATA / "resources")
                field, raw, area, info = field_cache(
                    Path(os.environ["LS_DR11_ROOT"]),
                    stage,
                    scan["field"],
                    scan["config"],
                    None,
                )
                assert info == scan["inputs"]
                counts = select(raw, field, area, scan["config"])[1]
                assert all(v == scan["cutflow"][k] for k, v in counts.items())
                del raw, area
                phot.DATA = stage
                try:
                    obj, stars = fit()
                finally:
                    phot.DATA = DATA
        union = set()
        for r in aliases:
            f = PREV / "evidence/members" / (r["number"] + ".npz")
            if f.is_file():
                with np.load(f) as a:
                    union.update(map(tuple, a["source_id"][a["probability"] >= 0.2]))
        obj.update(
            high_member_union=len(union),
            high_members_in_aperture=len(union & set(map(tuple, stars["source_id"]))),
            aliases=[r["number"] for r in aliases],
            scan_hash=bind["scan_hash"],
        )
        np.savez_compressed(out / "stars" / (cid + ".npz"), **stars)
        write_json(result, obj)
        return cid, "measured"
    except Exception as exc:
        return cid, repr(exc)


def main(out, stage, workers):
    for k in ("fits", "stars"):
        (out / k).mkdir(exist_ok=True)
    rows = {r["number"]: r for r in read_csv(MASTER)}
    mapping = read(out / "mapping.json")
    index = {b["number"]: b for b in read(ARCHIVE / "branch_bindings.json")}
    for name in ("bindings.private.json", "screen.private.json"):
        index.update((b["number"], b) for b in read(PAST / name))
    tasks = []
    for cid, g in mapping.items():
        ids = g["aliases"]
        if stage == "pilot" and not set(ids) & {"22", "65", "80"}:
            continue
        if stage == "production" and set(ids) & {"22", "65", "80"}:
            continue
        tasks.append(
            (
                cid,
                [rows[n] for n in ids],
                archive_binding(rows[g["anchor"]], index),
                out,
            )
        )
    for r in rows.values():
        if stage == "production":
            break
        if r["science_state"] == "known_positive_control" or r["number"] in {
            "28",
            "50",
            "N140",
        }:
            try:
                b = archive_binding(r, index)
            except ValueError:
                continue
            tasks.append(("control-" + r["number"], [r], b, out))
    with ProcessPoolExecutor(workers) as pool:
        for result in pool.map(one, tasks, chunksize=1):
            print(*result, flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]), sys.argv[2], int(sys.argv[3]))
