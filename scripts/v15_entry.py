"""Evaluate alternative saved modes only at failed representatives; diagnose three exact missing seeds."""

import math
from pathlib import Path
from collections import Counter
import numpy as np
from ls_satsearch.run import sha, read_csv, write_csv, write_json
from ls_satsearch.review import fit_at_peak
from ls_satsearch.search import CMD
from scripts.v14_post_review import ROOT, QUAL, DATA, fit_row, verify, compact
from scripts.v14_post_photometry import local_data, measure, richness
from scripts.v14_post_controls import clean, candidate
from scripts.v14_post_images import measure as images
from scripts.v14_closure_controls import geometry_inputs
from scripts.v15_candidate import read, OUT, OLD, bindings


def main():
    dest = OUT / "entry"
    for f in ["measurements", "images", "members"]:
        (dest / f).mkdir(exist_ok=True, parents=True)
    det = {r["detection_id"]: r for r in read_csv(QUAL)}
    scans = {
        (s, r["field"]): r
        for r in geometry_inputs()[0]["records"]
        for s in r.get("qualified_source_tables", [])
    }
    env = {r["key"]: r for r in read_csv(OLD / "environment.private.csv")}
    passed = {
        r["unit"]
        for r in read_csv(OLD / "new_screen_summary.csv")
        if r["number"] in read(OLD / "new_review_ids.json")
    }
    prior = {r["unit"]: r for r in bindings().values()}
    metrics = {
        r["number"]: r for f in ["private_master.csv", "new_screen_summary.csv"] for r in read_csv(OLD / f)
    }
    modes = read_csv(OLD / "mode_audit.private.csv")
    alts = [
        m
        for m in modes
        if m["unit"] in prior
        and m["member_hash"] != prior[m["unit"]]["member_hash"]
        and (m["baseline_joint"] == "True" or m["reverse"] == "True")
        and clean(env[m["member_hash"]])
        and clean(env[m["detection"]])
    ]
    needed = {(m["detection"], m["member_hash"]) for m in alts}
    lookup = {
        (r["detection_id"], r["membership_sha256"]): r
        for r in read_csv(ROOT / "catalogue/candidate_modes.csv")
        if r["source_kind"] == "C_followup" and (r["detection_id"], r["membership_sha256"]) in needed
    }
    rows = []
    seen = set()
    for m in alts:
        rep = prior[m["unit"]]
        pm = metrics[rep["number"]]
        if (
            pm["disposition"]
            in (
                "photometric_follow_up",
                "locally_supported_pending_controls",
                "known_positive_control",
                "known_system_compatible",
            )
            or m["unit"] in passed
        ):
            continue
        if (m["unit"], m["member_hash"]) in seen:
            continue
        seen.add((m["unit"], m["member_hash"]))
        mc = lookup.get((m["detection"], m["member_hash"]))
        if not mc:
            raise ValueError("unbound alternate passing mode")
        d = det[m["detection"]]
        scan = scans[d["input"], d["field"]]
        path = DATA / mc["membership_data_path"]
        verify(path, m["member_hash"])
        key = "alt-" + str(len(rows) + 1)
        row = dict(
            rep,
            number=key,
            mode=fit_row(mc),
            member=str(path),
            member_hash=m["member_hash"],
            scan=scan["manifest"],
        )
        measure(row, dest)
        mo = read(dest / "measurements" / (key + ".json"))
        good = candidate(mo)
        image_good = False
        if good:
            images(row, directory=dest)
            im = read(dest / "images" / (key + ".json"))
            bands = [v for s in im["sources"] for b in "gr" if (v := s.get(b))]
            image_good = (
                len(bands) >= 4
                and sum(v["rms_residual_noise"] > 2 and v["fractional_abs_residual"] > 0.5 for v in bands)
                < 2
            )
        rows.append(
            dict(
                unit=m["unit"],
                representative=rep["number"],
                alternative=key,
                hash=m["member_hash"],
                origin=m["origin"],
                local_pass=good,
                image_pass=image_good,
                dm=m["dm"],
                ts=m["ts"],
                drop3=m["drop3"],
            )
        )
    if rows:
        write_csv(dest / "fallback.csv", rows)
    # Compare compact vs wider eligible A records with no existing C. Exclude flagged hosts.
    records = {r["detection"]: r for r in read_csv(OUT / "record_status.private.csv")}
    options = []
    for s in read_csv(OUT / "seed_status.private.csv"):
        if (
            s["any_C"] == "True"
            or records[s["detection"]]["context"] == "True"
            or not 16.5 <= float(s["dm"]) <= 20.75
        ):
            continue
        options.append(s)
    tested = []
    seen = set()
    for typ, limit in [(True, 2), (False, 1)]:
        count = 0
        for s in sorted(
            options, key=lambda v: -float(v["score"]) / max(float(det[v["detection"]]["cutoff"]), 1e-12)
        ):
            if compact(s) != typ or s["unit"] in seen or s["field"] in seen:
                continue
            seen.update([s["unit"], s["field"]])
            count += 1
            sc = scans[s["input"], s["field"]]
            ra, dec, dm, rh = map(float, [s["seed_ra_deg"], s["seed_dec_deg"], s["dm"], s["rh_arcmin"]])
            row = dict(mode=dict(fit_ra_deg=ra, fit_dec_deg=dec), scan=sc["manifest"])
            f, area, _, sam, _, _, model, cfg, ids = local_data(row, max(75, 9 * rh))
            x, y = f.xy(ra, dec)
            cmd = CMD(sam, model, cfg)
            fit = fit_at_peak(dict(x=x, y=y, dm=dm, rh_arcmin=rh), sam, f, area, cmd)
            rec = dict(
                detection=s["detection"],
                unit=s["unit"],
                rank=s["peak_rank"],
                compact_seed=typ,
                field=s["field"],
                seed_dm=dm,
                seed_rh=rh,
                score=s["score"],
                cut=det[s["detection"]]["cutoff"],
                status="insufficient_background",
            )
            if fit:
                opt, stat, idx, p, _ = fit
                n = stat["richness"]
                q = p / np.maximum(1 - p, 1e-15) / max(n, 1e-15)
                drop = richness(np.sort(q)[:-3], stat["profile_integral"])[0]
                path = dest / "members" / (s["unit"] + ".npz")
                np.savez_compressed(path, source_ids=ids[idx], probability=p)
                rec.update(
                    status="diagnostic_complete",
                    member_sha=sha(path),
                    fit_dm=opt["dm"],
                    fit_rh=opt["rh_arcmin"],
                    drop3=drop,
                    **stat,
                )
            tested.append(rec)
            if count == limit:
                break
    if tested:
        write_csv(dest / "missing_fits.csv", tested)
    write_json(
        dest / "summary.json",
        dict(
            fallback_modes=len(rows),
            fallback_units=len(set(r["unit"] for r in rows)),
            fallback_pass_units=len({r["unit"] for r in rows if r["image_pass"]}),
            missing_diagnostics=len(tested),
            completed=sum(r["status"] == "diagnostic_complete" for r in tested),
            late_pass=sum(
                m["origin"] == "late" and (m["baseline_joint"] == "True" or m["reverse"] == "True")
                for m in modes
            ),
        ),
    )


if __name__ == "__main__":
    main()
