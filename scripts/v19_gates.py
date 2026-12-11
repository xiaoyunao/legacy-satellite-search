"""Reconcile per-branch eligibility and isolate failed native-injection criteria."""

import json, os, sys
from pathlib import Path
from tempfile import TemporaryDirectory
from scripts.v19_inventory import MASTER, PREV
from scripts.v18_objects import (
    read,
    read_csv,
    write_json,
    PAST,
    ARCHIVE,
    MIGRATION,
    DATA,
)
from scripts.v14_post_controls import clean, candidate
from scripts.v14_post_review import compact


def numerical(m):
    c = m["counts"]
    faults = sum(
        p.get("FRACFLUX_R", 0) > 1
        or p.get("FRACMASKED_R", 0) > 0.5
        or p.get("FITBITS", 0) % 2 == 1
        for p in m["top"]
    )
    return dict(
        drop3=m["drop3"] >= 4,
        neff=m["neff"] >= 4,
        coverage=m["coverage"] >= 0.75,
        matched_ts=(m["matched_ts"] or 0) >= 4,
        bright_ts=(m["bright_ts"] or 0) >= 4,
        on_count=c["cmd"]["on"] >= 5,
        annulus_excess=c["cmd"]["excess"] > 0,
        sector_excess=c["cmd"]["matched_excess"] > 0,
        bright_excess=c["bright_cmd"]["matched_excess"] > 0,
        extended_contrast=c["ext_cmd"]["matched_excess"] < c["cmd"]["matched_excess"],
        contributor_quality=faults <= 1,
    )


def optional(p):
    return read(p) if p.exists() else {}


def gates(out):
    entries = {}
    for r in read_csv(MASTER):
        if r["assessment"] != "1":
            continue
        n = r["number"]
        branches = {}
        for a in json.loads(r["alternate_measurements"] or "[]"):
            b = a["branch"]
            m = optional(ARCHIVE / "branches/measurements" / (b + ".json"))
            if not m:
                continue
            o = optional(ARCHIVE / "branches/outcomes" / (b + ".json"))
            e = a.get("entry_evidence", {})
            im = o.get("images", {})
            sky = o.get("sky", {})
            loc = optional(ARCHIVE / "branches/local" / (b + ".json"))
            branches[b] = dict(
                **numerical(m),
                domain=True,
                environment=e.get("environment_ok"),
                image=im.get("center_supported")
                and im.get("bands", 0) >= 4
                and im.get("suspect", 0) < 2,
                control=(
                    (sky["N"] >= 16 and sky["k"] == 0)
                    if "N" in sky and "k" in sky
                    else None
                ),
                dual=dual(loc),
            )
        if n not in branches:
            m = optional(PAST / "measurements" / (n + ".json"))
            l = optional(MIGRATION / "local" / (n + ".json"))
            ctl = optional(MIGRATION / "joint" / (n + ".json"))
            b = r["primary_characterization_mode"] or n
            if not m:
                m = optional(ARCHIVE / "branches/measurements" / (b + ".json"))
            if not l:
                l = optional(ARCHIVE / "branches/local" / (b + ".json"))
            if not ctl:
                ctl = optional(ARCHIVE / "branches/outcomes" / (b + ".json")).get(
                    "sky", {}
                )
            k = r["known_offset_arcmin"]
            h = r["nearest_known_rh"]
            t = dict(
                domain=compact(dict(dm=r["dm"], rh_arcmin=r["rh_arcmin"])),
                environment=clean(
                    dict(
                        separation=float(k or 9999),
                        known_rh=float(k) / float(h) if k and h and float(h) > 0 else 0,
                        sga_radius=r["sga_radius"],
                    )
                ),
                image=(
                    (
                        int(r["measured_bands_on_top3"]) >= 4
                        and int(r["suspicious_band_stamps"] or 0) < 2
                    )
                    if r["measured_bands_on_top3"]
                    else None
                ),
                control=(ctl["N"] >= 16 and ctl["k"] == 0) if ctl else None,
                dual=dual(l),
            )
            t.update(numerical(m) if m else {"numerical": None})
            branches[n] = t
        states = [
            (
                "fail"
                if any(v is False for v in b.values())
                else "missing" if None in b.values() else "pass"
            )
            for b in branches.values()
        ]
        entries[n] = dict(
            branches=branches,
            status=(
                "pass"
                if "pass" in states
                else "missing" if "missing" in states else "fail"
            ),
        )
    write_json(out / "criteria.json", entries)


def dual(l):
    if not l:
        return None
    return bool(
        all(l["checks"].values())
        and (l["dual_matched_TS"] or 0) >= 4
        and l["bright_cmd_excess"] > 0
        and l["dual_cmd_excess"] > 0
    )


def injections(out):
    from scripts.v18_replay import replay, ROOT

    os.environ["LS_AUDIT_NUMERICAL"] = "1"
    sel = read_csv(PREV / "analysis/saved_injections.csv")
    sources = {
        (r["site"], r["trial"]): r
        for r in read_csv(ROOT / "statistics/accepted_trials.csv")
    }
    target = out / "injections"
    target.mkdir(exist_ok=True)
    from contextlib import nullcontext

    restored = next((f.parent.parent for f in out.glob("tmp*/cache/v13_select*")), None)
    with nullcontext(str(restored)) if restored else TemporaryDirectory(dir=out) as tmp:
        p = Path(tmp)
        if not (p / "resources").exists():
            (p / "resources").symlink_to(DATA / "resources")
        os.environ["LS_REPLAY_CACHE"] = tmp
        for row in sel:
            if row["spatial"] == "True" and row["numerical"] == "False":
                print(replay((sources[row["site"], row["trial"]], target)), flush=True)


if __name__ == "__main__":
    dest = Path(sys.argv[1])
    gates(dest)
    injections(dest)
