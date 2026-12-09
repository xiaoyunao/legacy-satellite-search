"""Compile private evidence sheets and public aggregate endpoints after real measurements."""

from collections import Counter
from itertools import combinations
from pathlib import Path
import json
import math
import numpy as np
from scripts.v14_post_controls import candidate, clean
from scripts.v14_post_review import OUT, OLD, ROOT, read, verify, separation
from ls_satsearch.run import write_csv, write_json, read_csv


def table(rows, col):
    return dict(Counter(r[col] for r in rows))


def subset(rows):
    return dict(records=len(rows), units=len({r["unit"] for r in rows}))


def main():
    original = read(OUT / "bindings.private.json")
    extra = read(OUT / "screen.private.json")
    erows = read_csv(OUT / "environment.private.csv")
    env = {r["key"]: r for r in erows}
    ar = read_csv(OUT / "record_audit.private.csv")
    mr = read_csv(OUT / "mode_audit.private.csv")
    groups = {}
    for r in mr:
        groups.setdefault(r["unit"], []).append(r)
    qualified = {r["detection"]: r for r in ar}
    seed_records = {}
    for entry in read_csv(ROOT / "catalogue/candidate_modes.csv"):
        det = entry["detection_id"]
        if (
            det in qualified
            and entry["source_kind"] == "blind_peak"
            and entry["channel"] == entry["policy"] == "A_base"
            and entry["role"] == "pilot_eval"
            and float(entry["budget"]) == 0.3
        ):
            seed_records.setdefault(det, []).append(
                {
                    k: entry[k]
                    for k in ("record_id", "rank", "score", "dm", "rh_arcmin", "ra_deg", "dec_deg")
                }
            )
    final = []
    significant = []
    for row in original + extra:
        num = row["number"]
        mode = row["mode"]
        m = OUT / "measurements" / (num + ".json")
        m = read(m) if m.exists() else None
        e = env[num if row["batch"] != "screen" else row["member_hash"]]
        images = OUT / "images" / (num + ".json")
        images = read(images) if images.exists() else {}
        image_rows = [v for src in images.get("sources", []) for band in "gr" if (v := src.get(band))]
        badimages = sum(
            v["fractional_abs_residual"] > 0.5 and v["rms_residual_noise"] > 2 for v in image_rows
        )
        cd = OUT / "controls" / (num + ".json")
        ctl = read(cd) if cd.exists() else {}
        zpath = OUT / "z" / (num + ".json")
        z = (
            [
                v["z"]["pull"]
                for v in read(zpath)["sources"]
                if v.get("z") and v["z"]["status"] == "measured"
            ]
            if zpath.exists()
            else []
        )
        alts = []
        if row["batch"] == "main":
            for t in row["alternatives"]:
                verify(Path(t["path"]), t["sha"])
                a = read(t["path"])["mode"]
                alts.append([float(a["fit_dm"]), float(a["fit_rh_arcmin"]), float(a["ts"])])
        else:
            alts = [
                [float(a["dm"]), float(a["rh"]), float(a["ts"])]
                for a in groups.get(row["unit"], [])
                if a["member_hash"] != row["member_hash"]
            ]
        ra, dec, dm, rh = [
            float(mode[k]) for k in ("fit_ra_deg", "fit_dec_deg", "fit_dm", "fit_rh_arcmin")
        ]
        plausible = bool(m and candidate(m))
        if row["control"]:
            disp = "known_positive_control"
        elif (
            float(e["separation"]) < max(2, float(e["known_rh"] or 0))
            and e["known_dm"]
            and abs(float(e["known_dm"]) - dm) <= 0.75
        ):
            disp = "known_system_compatible"
        elif not clean(e):
            disp = "host_environment_unresolved"
        elif row["assessment"] == "0":
            disp = "human_rejected"
        elif not m:
            disp = "incomplete"
        elif len(image_rows) < 4:
            disp = "insufficient_native_images"
        elif badimages >= 2:
            disp = "image_residual_concern"
        elif not plausible:
            disp = "limited_local_evidence"
        elif ctl and ctl["N"] >= 16 and ctl["k"] == 0:
            disp = "photometric_follow_up"
        elif ctl and ctl["N"] >= 16 and ctl["k"] > 0:
            disp = "competing_local_background"
        else:
            disp = "locally_supported_pending_controls"
        if (
            row["batch"] == "screen"
            and plausible
            and clean(e)
            and len(image_rows) >= 4
            and badimages < 2
            and disp != "known_system_compatible"
        ):
            significant.append(num)
        profile = OUT / "profiles" / (num + ".json")
        grid = read(profile)["grid"] if profile.exists() else ctl.get("grid", [])
        best = max(grid, key=lambda v: v["ts"]) if grid else {}
        nearmax = [v for v in grid if v["ts"] >= best["ts"] - 2]
        seeds = [
            seed
            for r in row["records"]
            for seed in seed_records.get(r["detection_id"], [])
            if float(seed["score"]) >= float(r["cutoff"])
        ]
        hosts = [
            {
                k: r.get(k)
                for k in (
                    "detection_id",
                    "known_system",
                    "known_environment_context",
                    "extended_galaxy_context",
                    "nearest_known_position_arcmin",
                )
            }
            for r in row["records"]
        ]
        env_a = [env[d] for d in row["detections"] if d in env]
        envelope = (
            {
                k: [min(v[k] for v in nearmax), max(v[k] for v in nearmax)]
                for k in ("dm", "rh", "dx", "dy", "richness")
            }
            if nearmax
            else {}
        )
        entry = dict(
            number=num,
            batch=row["batch"],
            assessment=row["assessment"],
            notes=row["notes"],
            confidence_archived_only=row["confidence"],
            unit=row["unit"],
            detections="|".join(row["detections"]),
            scan_hash=row["scan_hash"],
            membership_hash=row["member_hash"],
            original_C=row["context"],
            saved_unit_C_modes=len(groups.get(row["unit"], [])),
            seed_dm=mode.get("seed_dm"),
            seed_rh=mode.get("seed_rh_arcmin"),
            A_score=mode.get("discovery_score"),
            A_rank=mode.get("rank"),
            ra_deg=ra,
            dec_deg=dec,
            dm=dm,
            rh_arcmin=rh,
            rh_pc=1000 * 10 ** ((dm - 10) / 5) * math.tan(math.radians(rh / 60)),
            C_TS=float(mode["ts"]),
            drop3=float(mode["C_refit_TS_without_top3"]),
            neff=float(mode["effective_members"]),
            richness=mode["richness"],
            alternative_C_dm_rh_TS=json.dumps(alts),
            known_control=row["control"],
            nearest=e["nearest"],
            known_offset_arcmin=e["separation"],
            known_dm=e["known_dm"],
            sga=e.get("sga"),
            sga_radius=e.get("sga_radius"),
            disposition=disp,
            measured_bands_on_top3=len(image_rows),
            suspicious_band_stamps=badimages,
            control_N=ctl.get("N"),
            control_k=ctl.get("k"),
            control_fraction=ctl.get("tail"),
            grid_delta_TS_2_envelope=json.dumps(envelope),
            z_sources=len(z),
            z_within_2=sum(abs(v) <= 2 for v in z),
        )
        entry.update(
            selected_via=json.dumps(row.get("selection")),
            qualified_A_seeds=json.dumps(seeds),
            production_environment=json.dumps(hosts),
            audited_A_environment=json.dumps(env_a),
            nearest_known_rh=e["known_rh"],
            grid_solutions=len(grid),
            grid_argmax=json.dumps(best),
            grid_argmax_on_DM_boundary=best.get("dm") != dm if grid else None,
            grid_argmax_on_size_boundary=best.get("rh") != rh if grid else None,
            grid_argmax_shifted=bool(best.get("dx") or best.get("dy")) if grid else None,
        )
        if m:
            entry.update(
                coverage=m["coverage"],
                area_on=m["area_on"],
                area_off=m["area_off"],
                matched_TS=m["matched_ts"],
                local_baseline_TS=m["local_baseline_ts"],
                brighter_TS=m["bright_ts"],
                top3_share=m["top3_share"],
                conditions_core_off_matched=json.dumps(m["conditions"]),
                counts_core_off_matched=json.dumps(m["counts"]),
                matched_cmd_excess=m["counts"]["cmd"]["matched_excess"],
                matched_extended_excess=m["counts"]["ext_cmd"]["matched_excess"],
                forced_top3=sum(int(v.get("FITBITS", 0)) & 1 for v in m["top"]),
                nearest_companion_arcsec=(
                    min(v["neighbor_arcsec"] for v in m["top"]) if m["top"] else None
                ),
            )
        final.append(entry)
    # Only merge mutually supported near-centres with overlapping high-weight identities.
    pairs = []
    binding = {r["number"]: r for r in original + extra}
    for a, b in combinations(final, 2):
        dist = separation(a["ra_deg"], a["dec_deg"], b["ra_deg"], b["dec_deg"])
        if dist > max(2, min(a["rh_arcmin"], b["rh_arcmin"])):
            continue
        chosen = []
        for x in (a, b):
            with np.load(binding[x["number"]]["member"]) as ar1:
                ids = ar1["source_ids"]
                p = ar1["probability"]
                chosen.append({tuple(i) for i in ids[p >= 0.1]})
        overlap = len(set.intersection(*chosen)) / max(1, min(len(v) for v in chosen))
        pairs.append(
            dict(
                first=a["number"],
                second=b["number"],
                arcmin=dist,
                delta_dm=abs(a["dm"] - b["dm"]),
                overlap=overlap,
                matching=overlap >= 0.5 and abs(a["dm"] - b["dm"]) <= 0.5,
            )
        )
    prior = {r["number"] for r in original}
    for p in pairs:
        if (
            p["matching"]
            and (p["first"] in prior or p["first"] in significant)
            and p["second"] in significant
        ):
            significant.remove(p["second"])
    for entry in final:
        num = entry["number"]
        entry["checked_nearby_units"] = json.dumps(
            [p for p in pairs if num in (p["first"], p["second"])]
        )
    write_csv(OUT / "private_master.csv", final[: len(original)])
    write_csv(OUT / "new_screen_summary.csv", final[len(original) :])
    write_csv(
        OUT / "private_duplicates.csv",
        pairs,
        keys=("first", "second", "arcmin", "delta_dm", "overlap", "matching"),
    )
    write_json(OUT / "new_review_ids.json", significant)
    compact = [r for r in ar if r["previous"] != "no_compact_A"]
    stale = read_csv(OLD / "candidate_audit/unattempted_seed_join.private.csv")
    roll = dict(
        human={
            k: table([r for r in original if r["batch"] == k], "assessment")
            for k in ("main", "addition")
        },
        human_units=len({r["unit"] for r in original}),
        detections=len(ar),
        fit_modes=len(mr),
        late_modes=sum(r["origin"] == "late" for r in mr),
        late_records=subset([r for r in ar if int(r["late"])]),
        late_joint_modes=sum(r["origin"] == "late" and r["baseline_joint"] == "True" for r in mr),
        late_reverse_modes=sum(r["origin"] == "late" and r["reverse"] == "True" for r in mr),
        historical_compact_missing_seeds=sum(r["exact_C_after_freeze"] == "False" for r in stale),
        historical_no_C_current=subset(
            [
                r
                for r in compact
                if r["previous"] == "C_missing_information_pending" and int(r["fits"]) == 0
            ]
        ),
        context_strong_unreviewed=subset(
            [r for r in ar if int(r["joint"]) and r["context"] == "True" and r["presented"] == "False"]
        ),
        reverse_unreviewed=subset([r for r in ar if int(r["reverse"]) and r["presented"] == "False"]),
        reverse_without_original_context=subset(
            [
                r
                for r in ar
                if int(r["reverse"]) and r["presented"] == "False" and r["context"] == "False"
            ]
        ),
        excluded_mode_reasons=dict(Counter(k for r in mr for k in r["failures"].split("|") if k)),
        measured_human=sum("coverage" in r for r in final[: len(original)]),
        measured_retained=sum("coverage" in r for r in final if r["assessment"] == "1"),
        retained_outcomes=table([r for r in final if r["assessment"] == "1"], "disposition"),
        reviewed_controls=table([r for r in original if r["control"]], "assessment"),
        raw_human_overlaps=sum(
            p["first"] in prior and p["second"] in prior and p["matching"] for p in pairs
        ),
        extra_measured=len(extra),
        new_review_pages=len(significant),
        known_confirmed_new=0,
        deep_controls=[
            dict(N=r["control_N"], k=r["control_k"], z=r["z_sources"])
            for r in final
            if r["control_N"] is not None
        ],
    )
    retained = [r for r in final if r["assessment"] == "1"]
    assert len(original) == 162 and len(retained) == roll["measured_retained"] == 83
    assert all(r["grid_solutions"] for r in retained)
    assert all("coverage" in r for r in final[len(original) :])
    assert len([p for p in final if p["control_N"] is not None]) == 10
    assert all((OUT / "images" / (r["number"] + ".json")).exists() for r in final if "coverage" in r)
    roll.update(
        reviewed_originals=len(original),
        retained_unit_count=len({r["unit"] for r in retained}),
        retained_member_duplicates=sum(
            p["matching"]
            and all(n in {r["number"] for r in retained} for n in (p["first"], p["second"]))
            for p in pairs
        ),
        review_by_batch={
            b: table([r for r in retained if r["batch"] == b], "disposition")
            for b in ("main", "addition")
        },
        joint_total=subset([r for r in ar if int(r["joint"])]),
        reverse_total=subset([r for r in ar if int(r["reverse"])]),
        late_unreviewed=subset([r for r in ar if int(r["late"]) and r["presented"] == "False"]),
        new_screen_outcomes=table(final[len(original) :], "disposition"),
        image_groups=sum(r["measured_bands_on_top3"] > 0 for r in final),
        new_aliases_deduplicated=len(significant),
    )
    write_json(OUT / "public_summary.json", roll)


if __name__ == "__main__":
    main()
