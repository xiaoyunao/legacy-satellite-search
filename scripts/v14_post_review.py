"""Post-assessment binding and exact-seed audit. Run in the frozen review revision."""

import json
import os
from collections import Counter, defaultdict
from pathlib import Path

from ls_satsearch.run import read_csv, sha, write_csv, write_json
from scripts.v14_closure_controls import geometry_inputs
from scripts.v14_closure_review import (
    PRIVATE,
    PROD,
    ROOT,
    compact,
    fit_row,
    fits as source_rows,
    separation,
)

DATA = Path(os.environ["LS_SAT_DATA"])
OUT = DATA / "runs/v14/post_review_20261209"
OLD = OUT.parent / "science_closure_20261209"
DOUBLE = OUT.parent / "human_review/final_private/double_v4"
QUAL = PROD / "reconciled/qualified_discovery_records.csv"


def read(p):
    return json.loads(Path(p).read_text())


def verify(path, expected):
    if sha(path) != expected:
        raise ValueError(f"Provenance mismatch: {path}")


def bind():
    intake = read(OUT / "intake.json")
    labels = {}
    for filename, info in intake["files"].items():
        verify(OUT / filename, info["filled"])
        labels.update({r["number"]: r for r in read_csv(OUT / filename)})
    assert len(labels) == 162
    regpath = DOUBLE / "registration.json"
    verify(
        regpath,
        read(
            Path.home()
            / "projects/legacy-satellite-search/releases/v14-final-4-metadata/archive_receipt.json"
        )["registration_sha256"],
    )
    reg = read(regpath)
    key = PRIVATE / "final_assembly/held_context_key.json"
    verify(key, reg["sources"]["original_key"])
    units = read(key)["units"]
    records = {r["detection_id"]: r for r in read_csv(QUAL)}
    result = []
    for page in reg["main"]:
        num = str(page["number"])
        unit = units[page["original_unit_index"]]
        t = page["primary"]
        context = Path(t["context_manifest"])
        verify(context, t["context_manifest_sha256"])
        ctx = read(context)
        ids = unit["production_record_ids"]
        result.append(
            dict(
                **labels[num],
                batch="main",
                unit=unit["unit_id"],
                control=unit["control"],
                detections=ids,
                records=[records[d] for d in ids if d in records],
                selection=unit["selection"],
                mode=ctx["mode"],
                seed=ctx["original_discovery_seed"],
                scan=t["manifest"],
                scan_hash=t["scan_sha256"],
                member=t["membership"],
                member_hash=t["membership_sha256"],
                context=str(context),
                alternatives=[
                    dict(path=x["context_manifest"], sha=x["context_manifest_sha256"])
                    for x in page["alternatives"]
                ],
            )
        )
    folder = OLD / "review_addendum"
    planpath = OLD / "candidate_audit/addition_plan.private.json"
    cross = read(folder / "addendum_crosswalk.private.json")
    verify(planpath, cross["source_sha256"])
    assert cross["source_sha256"] == read(folder / "addendum_receipt.json")["source_sha256"]
    plans = {r["unit_id"]: r for r in read(planpath)}
    sources = {
        (src, r["field"]): r
        for r in geometry_inputs()[0]["records"]
        for src in r.get("qualified_source_tables", [])
    }
    for page in cross["pages"]:
        num = page["number"]
        verify(folder / "rendered" / num / "receipt.json", page["receipt_sha256"])
        item = plans[page["unit_id"]]
        m, r = item["mode"], item["record"]
        assert (m["record_id"], m["detection_id"], m["membership_sha256"]) == (
            page["C_record_id"],
            page["detection_id"],
            page["membership_sha256"],
        )
        scan = sources[r["input"], r["field"]]
        assert scan["manifest_sha256"] == page["scan_sha256"]
        result.append(
            dict(
                **labels[num],
                batch="addition",
                unit=item["unit_id"],
                control=None,
                detections=[r["detection_id"]],
                records=[r],
                selection="discovery supplement",
                mode=fit_row(m),
                scan=scan["manifest"],
                scan_hash=page["scan_sha256"],
                member=str(DATA / m["membership_data_path"]),
                member_hash=m["membership_sha256"],
                context=m["record_id"],
                alternatives=[],
                seed={},
            )
        )
    for row in result:
        verify(Path(row["member"]), row["member_hash"])
        verify(Path(row["scan"]), row["scan_hash"])
    assert len({r["unit"] for r in result}) == len(result) == 162
    write_json(OUT / "bindings.private.json", result)


def seedkey(r, raw=False):
    cols = (
        ("rank", "seed_dm", "seed_rh_arcmin", "discovery_score")
        if raw
        else ("rank", "dm", "rh_arcmin", "score")
    )
    return tuple(float(r[k]) for k in cols)


def audit():
    frame = PRIVATE / "final_population/frame.csv"
    verify(frame, read(frame.with_name("registration.json"))["frame_sha256"])
    units = {p: r["unit_id"] for r in read_csv(frame) for p in r["position_ids"].split("|")}
    det = {r["detection_id"]: r for r in read_csv(QUAL)}
    keys = {(r["input"], r["group_id"], r["field"]): d for d, r in det.items()}
    old = {
        r["detection_id"]: r
        for r in read_csv(OLD / "candidate_audit/compact_candidate_route.private.csv")
    }
    shown = {r["unit"] for r in read(OUT / "bindings.private.json")}
    stars = defaultdict(dict)
    fits = defaultdict(dict)
    for m in read_csv(ROOT / "catalogue/candidate_modes.csv"):
        d = m["detection_id"]
        if d not in det:
            continue
        if (
            m["source_kind"] == "blind_peak"
            and m["role"] == "pilot_eval"
            and m["channel"] == m["policy"] == "A_base"
            and float(m["budget"]) == 0.3
            and float(m["score"]) >= float(det[d]["cutoff"])
        ):
            stars[d][seedkey(m)] = m
        if m["source_kind"] == "C_followup" and m["fit_status"] == "complete":
            path, line = m["record_id"].rsplit(":", 1)
            row = source_rows(path)[int(line) - 1]
            assert (
                row["field"] == m["field"]
                and row["candidate_group_id"] == m["group_id"]
                and (row.get("membership_sha256") or "") == m["membership_sha256"]
            )
            fits[d][seedkey(row, True), m["membership_sha256"]] = (row, "original")
    selected = PRIVATE / "selected_C"
    late = Counter()
    for f in sorted(selected.glob("[0-9][0-9][0-9][0-9]/group_review_modes.csv")):
        origin = read(f.parent / "provenance.json")["input"]
        for row in read_csv(f):
            if row["fit_status"] != "complete":
                continue
            d = keys[origin, row["candidate_group_id"], row["field"]]
            k = seedkey(row, True), row["membership_sha256"]
            verify(DATA / row["membership_data_path"], row["membership_sha256"])
            late[d] += 1
            fits[d].setdefault(k, (row, "late"))
    summary = []
    modes = []
    for d, r in det.items():
        uid = units[r["provisional_position_id"]]
        context = bool(
            r["known_system"]
            or r["known_environment_context"]
            or r["extended_galaxy_context"]
            or float(r["nearest_known_position_arcmin"] or 999) <= 30
        )
        reasons = Counter()
        strong = reverse = 0
        for (k, member), (row, src) in fits[d].items():
            a = stars[d].get(k)
            c = dict(dm=row["fit_dm"], rh_arcmin=row["fit_rh_arcmin"])
            bad = []
            if not a:
                bad.append("unmatched_qualified_A_seed")
            if not compact(c):
                bad.append("C_size_or_DM")
            if float(row["C_refit_TS_without_top3"] or 0) < 4:
                bad.append("top3_instability")
            if float(row.get("effective_members") or 0) < 4:
                bad.append("low_effective_members")
            if float(row.get("cmd_on_snr7") or 0) < 5:
                bad.append("low_CMD_count")
            if not member:
                bad.append("missing_members")
            if a and separation(
                float(a["ra_deg"]),
                float(a["dec_deg"]),
                float(row["fit_ra_deg"]),
                float(row["fit_dec_deg"]),
            ) > max(2, k[2]):
                bad.append("center_shift")
            if a and not compact(a):
                bad.append("A_size_or_DM")
            if abs(float(c["dm"]) - k[1]) > 0.25:
                bad.append("distance_shift")
            if row.get("image_centre_complete") != "True":
                bad.append("missing_image")
            reverse_pass = bool(bad) and set(bad) <= {"A_size_or_DM", "distance_shift", "missing_image"}
            reverse += reverse_pass
            strong += not bad
            reasons.update(bad)
            modes.append(
                dict(
                    detection=d,
                    unit=uid,
                    rank=k[0],
                    member_hash=member,
                    origin=src,
                    baseline_joint=not bad,
                    reverse=reverse_pass,
                    failures="|".join(bad),
                    context_A=context,
                    C_nearest=row.get("nearest_known"),
                    C_nearest_arcmin=row.get("nearest_known_arcmin"),
                    C_ra=row["fit_ra_deg"],
                    C_dec=row["fit_dec_deg"],
                    dm=c["dm"],
                    rh=c["rh_arcmin"],
                    ts=row["ts"],
                    drop3=row["C_refit_TS_without_top3"],
                )
            )
        summary.append(
            dict(
                detection=d,
                unit=uid,
                context=context,
                previous=old.get(d, {}).get("state", "no_compact_A"),
                presented=uid in shown,
                qualified_seeds=len(stars[d]),
                fits=len(fits[d]),
                late=late[d],
                joint=strong,
                reverse=reverse,
                failures=json.dumps(reasons),
                field=r["field"],
            )
        )
    write_csv(OUT / "record_audit.private.csv", summary)
    write_csv(OUT / "mode_audit.private.csv", modes)
    print("Audited records, modes", len(summary), len(modes), flush=True)


if __name__ == "__main__":
    if not (OUT / "bindings.private.json").exists():
        bind()
    audit()
