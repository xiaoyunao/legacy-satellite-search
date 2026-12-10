"""Assemble the fixed labelled release and its measured scientific evidence."""

import argparse
import csv
from collections import Counter
import json
from pathlib import Path

from astropy.coordinates import SkyCoord
import numpy as np
from scipy.spatial import cKDTree

from ls_satsearch.run import read_csv, sha, write_json
from scripts.v14_post_review import read, compact
from scripts.v14_post_controls import candidate
from scripts.v17_catalog import ARCHIVE
from scripts.v18_objects import LABELS, MIGRATION, PAST
from scripts.v18_inference import table

LVDB_COMMIT = "8c9a56e42752c8dbcdfc891ebbc3db632770974f"


def maybe(path):
    return read(path) if path.is_file() else {}


def coordinate(r):
    return SkyCoord(float(r["ra_deg"]), float(r["dec_deg"]), unit="deg")


def references():
    indexed = {}
    for path in sorted((LABELS.parent / "reference").glob("*.csv")):
        for r in read_csv(path):
            if r.get("ra") and r.get("dec"):
                indexed[r["key"]] = dict(r, source=path.name)
    name_key = lambda v: "".join(c.lower() for c in v if c.isalnum())
    known = {name_key(q.get("name", "")) for q in indexed.values()}
    for file in ("roster.csv", "euclid_dr1_mw.csv"):
        for row in read_csv(Path("references/census_comparison") / file):
            key = name_key(row["name"])
            if key in known:
                continue
            known.add(key)
            radius = row.get("theta_h_arcmin", row.get("semimajor_h_arcmin", ""))
            if radius and row.get("ellipticity"):
                radius = float(radius) * np.sqrt(1 - float(row["ellipticity"]))
            indexed["literature_" + key] = dict(
                name=row["name"],
                key=key,
                ra=row["ra_deg"],
                dec=row["dec_deg"],
                rhalf=radius,
                distance_modulus=row["published_dm"],
                ref_structure=row["reference"],
                source=file,
            )
    return list(indexed.values())


def reference_matches(row, ref, sky):
    c = coordinate(row)
    sep = c.separation(sky).arcmin
    found = []
    ranges = json.loads(row["profile_ranges_two_backgrounds"] or "[]")
    dms = [float(row["profile_dm"] or row["dm"]), float(row["dm"])]
    for r in ranges:
        dms += r["dm"]
    rh = float(row["radius_arcmin"] or row["rh_arcmin"])
    for index in np.flatnonzero(sep < 180):
        r = ref[index]
        radius = float(r["rhalf"] or 0)
        d = float(r["distance_modulus"]) if r["distance_modulus"] else None
        offset = float(sep[index])
        limit = max(2.5, rh, 2 * radius)
        if offset > max(5, limit, 5 * radius):
            continue
        dmatch = None if d is None else min(dms) - 0.35 <= d <= max(dms) + 0.35
        st = (
            "position_and_distance_compatible"
            if offset <= limit and dmatch
            else (
                "positional_match_distance_unresolved"
                if offset <= limit and dmatch is None
                else "nearby_reference_environment"
            )
        )
        found.append(
            dict(
                alias=r.get("name") or r["key"],
                lvdb_key=r["key"],
                offset_arcmin=offset,
                object_radius_units=offset / rh,
                known_radius_units=offset / radius if radius else None,
                dm=d,
                distance_compatible=dmatch,
                state=st,
                reference=r["source"],
                literature_ref=r.get("ref_structure"),
                version=(
                    LVDB_COMMIT
                    if r["source"].startswith(("gc_", "dwarf_"))
                    else "frozen_project_literature_roster"
                ),
            )
        )
    return sorted(found, key=lambda x: x["offset_arcmin"])


def overlaps(rows, work):
    """Collapse exact shared units/record IDs or a majority of high-weight sources."""
    c = SkyCoord(
        [float(r["ra_deg"]) for r in rows],
        [float(r["dec_deg"]) for r in rows],
        unit="deg",
    )
    near = c.cartesian.xyz.value.T
    pairs = cKDTree(near).query_pairs(2 * np.sin(np.deg2rad(0.2) / 2))
    ids = {
        r["number"]: {tuple(v) for v in a["source_id"][a["probability"] >= 0.2]}
        for r in rows
        if (p := work / "members" / (r["number"] + ".npz")).is_file()
        for a in [np.load(p, allow_pickle=False)]
    }
    parents = list(range(len(rows)))
    flags = [[] for _ in rows]

    def parent(i):
        while i != parents[i]:
            i = parents[i]
        return i

    for i, j in sorted(pairs):
        a, b = rows[i], rows[j]
        d = float(c[i].separation(c[j]).arcmin)
        x, y = ids.get(a["number"], set()), ids.get(b["number"], set())
        shared = len(x & y)
        mode_dm = abs(float(a["dm"]) - float(b["dm"]))
        same = bool(a["unit"] and a["unit"] == b["unit"]) or bool(
            set(a["detections"].split("|")) & set(b["detections"].split("|")) - {""}
        )
        strong = (
            d <= max(float(a["rh_arcmin"]), float(b["rh_arcmin"]), 1.0)
            and shared >= 4
            and shared >= 0.5 * min(len(x), len(y))
        )
        if (
            same
            or strong
            or d <= max(1.0, float(a["rh_arcmin"]), float(b["rh_arcmin"]))
        ):
            flags[i].append(
                dict(
                    other=b["number"],
                    separation_arcmin=d,
                    dm_difference=mode_dm,
                    shared_contributors=shared,
                    same_physical_unit=same or strong,
                )
            )
            flags[j].append(
                dict(
                    other=a["number"],
                    separation_arcmin=d,
                    dm_difference=mode_dm,
                    shared_contributors=shared,
                    same_physical_unit=same or strong,
                )
            )
            if same or strong:
                parents[parent(j)] = parent(i)
    return {
        r["number"]: (rows[parent(i)]["number"], flags[i]) for i, r in enumerate(rows)
    }


def eligibility(r):
    alts = json.loads(r["alternate_measurements"] or "[]")
    passed = [v["branch"] for v in alts if v.get("entry_evidence", {}).get("qualifies")]
    if passed:
        return "passes_frozen_joint_criteria", passed
    n = r["number"]
    m = maybe(PAST / "measurements" / (n + ".json"))
    l = maybe(MIGRATION / "local" / (n + ".json"))
    ctl = maybe(MIGRATION / "joint" / (n + ".json"))
    if not all((m, l, ctl)) or not r["measured_bands_on_top3"]:
        return "incomplete_common_criteria", []
    offset = float(r["known_offset_arcmin"] or 9999)
    radius_units = float(r["nearest_known_rh"] or 0)
    radius = offset / radius_units if radius_units else 0.0
    separate = offset > max(5.0, 2 * radius)
    valid = (
        compact(dict(dm=r["dm"], rh_arcmin=r["rh_arcmin"]))
        and candidate(m)
        and all(l["checks"].values())
        and (l["dual_matched_TS"] or 0) >= 4
        and l["dual_cmd_excess"] > 0
        and l["bright_cmd_excess"] > 0
        and ctl["N"] >= 16
        and ctl["k"] == 0
        and separate
        and float(r["sga_radius"] or 9999) > 3
        and int(r["measured_bands_on_top3"]) >= 4
        and int(r["suspicious_band_stamps"] or 0) < 2
    )
    return (
        "passes_frozen_joint_criteria" if valid else "fails_one_or_more_common_criteria"
    ), []


def interpretation(row, fit, gaia, history, assoc, ps1):
    if row["science_state"] == "known_positive_control":
        return (
            "Known positive control",
            "Useful check on the stellar-population measurements",
        )
    if any(r["state"] == "position_and_distance_compatible" for r in assoc):
        return (
            "Compatible with a published system",
            "Compare membership and structure with the published system",
        )
    if (
        row["host_same_gr_sample"]
        or row["science_state"] == "host_environment_unresolved"
    ):
        return (
            "Host population remains a plausible explanation",
            "Test the host distance and spatial gradient with the same stars",
        )
    if (
        gaia.get("local_coherence_tail", 1) is not None
        and gaia.get("local_coherence_tail", 1) < 0.02
        and gaia.get("common_motion_tail", 0) > 0.05
    ):
        return (
            "Photometric object with candidate co-moving contributors",
            "Check motion and distance with additional secure members",
        )
    if gaia.get("parallax_excess_3sigma", 0) >= 2:
        return (
            "Nearby astrometric contaminants among contributors",
            "Refit without parallax-inconsistent sources and test a deeper main sequence",
        )
    if fit and max(fit["dm_edge_mass"], fit["radius_edge_mass"]) > 0.45:
        return (
            "Conditional structure or distance reaches the inference boundary",
            "Measure additional members and improve angular resolution",
        )
    if row["science_state"] == "locally_supported" and cmd_excess(ps1 or {}):
        return (
            "Local gr and independent PS1 CMD excess",
            "Measure the faint sequence and distinguish a compact system from foreground structure",
        )
    if row["science_state"] == "locally_supported":
        return (
            "Locally supported stellar-population candidate",
            "Measure the fainter main sequence in independent imaging",
        )
    return (
        "Photometric excess with the recorded robustness limitations",
        "Resolve the dominant local or matched-background ambiguity",
    )


def other_cached_imaging(row):
    paths = (Path("results/v14/0706/cadc_images_20261119/summary.json"),)
    return [
        {"file": str(path), "sha256": sha(path), "evidence": read(path)}
        for path in paths
        if path.is_file()
        and coordinate(row)
        .separation(SkyCoord(read(path)["ra_deg"], read(path)["dec_deg"], unit="deg"))
        .arcmin
        < 2
    ]


def cmd_excess(q):
    e = q.get("excess_poisson_scale")
    return e is not None and e > 0 and q.get("area_scaled_excess", 0.0) >= 3 * e


def cell_dm(mainfit):
    a = np.asarray(mainfit["dm_nodes"], dtype=float)
    nodes, prob = a[:, 0], a[:, 1]
    step = float(np.median(np.diff(nodes)))
    edges = np.r_[nodes - step / 2, nodes[-1] + step / 2]
    return np.interp([0.16, 0.5, 0.84], np.r_[0.0, np.cumsum(prob)], edges).tolist()


def main(work, out):
    out.mkdir(exist_ok=True, parents=True)
    snap = read(LABELS / "label_snapshot.json")
    assert (
        snap["manual_review_status"] == "complete"
        and sha(LABELS / "science_master.csv") == snap["labelled_catalog"]
    )
    all_rows = read_csv(LABELS / "science_master.csv")
    retained = [
        r
        for r in all_rows
        if r["assessment"] == "1" and r["science_state"] != "known_positive_control"
    ]
    assert len(all_rows) == 407 and len(retained) == 161
    assoc_units = overlaps(retained, work)
    refs = references()
    ref_sky = SkyCoord(
        [float(r["ra"]) for r in refs], [float(r["dec"]) for r in refs], unit="deg"
    )
    ps1path = work / "ps1.jsonl"
    ps1 = (
        {r["id"]: r for r in map(json.loads, ps1path.read_text().splitlines())}
        if ps1path.exists()
        else {}
    )
    sdsspath = work / "sdss.jsonl"
    sdss = (
        {r["id"]: r for r in map(json.loads, sdsspath.read_text().splitlines())}
        if sdsspath.exists()
        else {}
    )
    normal_template = ARCHIVE / "templates" / "des-12-00010.dat"
    header, model = table(normal_template)
    g, r, stage = model[
        :,
        [
            header.index(k)
            for k in ("g", "r", "stage" if "stage" in header else "label")
        ],
    ].T
    i = np.flatnonzero(stage < 2)
    turnoff = np.array((g, r))[:, i[np.argmin(g[i] - r[i])]]
    counts = Counter()
    colours = Counter()
    original_unique = set()
    for r in all_rows:
        n = r["number"]
        values = {}
        if r["assessment"] == "1":
            info = maybe(work / "objects" / (n + ".json"))
            mainfit = next(iter(info.get("conditional_backgrounds", [])), {})
            bands = maybe(work / "bands" / (n + ".json"))
            ext = maybe(work / "external" / (n + ".json"))
            gaia = ext.get("gaia_dr3", {})
            known = reference_matches(r, refs, ref_sky)
            unit, assoc = assoc_units.get(n, (n, []))
            state, reason = interpretation(r, mainfit, gaia, bands, known, ps1.get(n))
            select, branches = eligibility(r)
            p1 = ps1.get(n, {})
            sd = sdss.get(n, {})
            dm_bins = cell_dm(mainfit) if mainfit else None
            obs = json.loads(r["target_limits_gr"] or "null")
            target_dm = (dm_bins or [float(r["dm"])] * 3)[2]
            if not obs:
                obs = (turnoff + target_dm + 1).round(3).tolist()
            radius = float(r["radius_arcmin"] or r["rh_arcmin"])
            predicted_resolution = float(
                r["target_seeing_arcsec"]
                or min(
                    1.0,
                    0.5
                    * (
                        r.get("close_neighbor_arcsec")
                        and float(r["close_neighbor_arcsec"])
                        or 2.0
                    ),
                )
            )
            native = other_cached_imaging(r)
            members_file = work / "members" / (n + ".npz")
            bright_members = 0
            if members_file.is_file():
                with np.load(members_file, allow_pickle=False) as member:
                    bright_members = int(
                        np.sum(
                            (member["probability"] >= 0.5) & (member["gr"][:, 0] < 21.0)
                        )
                    )
            observation = (
                "host_membership_and_distance"
                if r["host_same_gr_sample"]
                or r["science_state"] == "host_environment_unresolved"
                else (
                    "higher_resolution_imaging"
                    if predicted_resolution < 0.6
                    else (
                        "stellar_spectroscopy"
                        if bright_members >= 3
                        and r["science_state"] == "locally_supported"
                        else "deeper_two_band_imaging"
                    )
                )
            )
            values = dict(
                science_analysis_state=state,
                dominant_ambiguity_and_observation=reason,
                statistical_unit=unit,
                overlap_candidates=assoc,
                science_novelty=(
                    "literature_match"
                    if any(
                        a["state"] == "position_and_distance_compatible" for a in known
                    )
                    else (
                        "close_reference_or_environment"
                        if known
                        else "no_compatible_match_in_pinned_roster"
                    )
                ),
                reference_associations=known,
                common_automatic_selection=select,
                common_selected_branches=branches,
                fit_inference_status=info.get("status", "pending"),
                conditional_inference=info,
                new_dm_interval=dm_bins,
                new_radius_pc_interval=mainfit.get("rh_pc"),
                new_distance_kpc_interval=(
                    (10 ** ((np.asarray(dm_bins) - 10) / 5)).tolist()
                    if dm_bins
                    else None
                ),
                predicted_followup_dereddened_gr_5sigma=obs,
                followup_seeing_arcsec=predicted_resolution,
                recommended_observation=observation,
                clean_bright_target_proxy_count=bright_members,
                angular_radius_to_g_seeing=(
                    radius * 60 / float(r["seeing_gr"].split(",")[0].strip("[ "))
                    if r["seeing_gr"]
                    and float(r["seeing_gr"].split(",")[0].strip("[ ")) > 0
                    else None
                ),
                new_MV_interval=mainfit.get("luminosity", {}).get("0.9", {}).get("MV"),
                new_muV_interval=mainfit.get("luminosity", {})
                .get("0.9", {})
                .get("muV"),
                conditional_native_i_z=bands,
                external_Gaia_DR3=gaia,
                public_DESI_DR1_RVS=ext.get("desi_dr1_rvs_individual", []),
                public_Cerny_2026_spectra=ext.get("cerny_2026_membership_spectra", []),
                independent_PS1_DR2_CMD=p1,
                independent_SDSS_DR18_CMD=sd,
                cached_external_imaging=native,
                other_imaging_status="DES/DELVE archive endpoint unavailable; no per-object HSC or other CFHT check",
            )
            if n in assoc_units:
                counts.update(
                    (
                        state,
                        select,
                        values["fit_inference_status"],
                        values["science_novelty"],
                    )
                )
                counts.update(
                    ["Gaia_queried"] * bool(gaia)
                    + ["Gaia_informative"] * bool(gaia.get("informative"))
                    + ["Gaia_common_motion_test"]
                    * bool(gaia.get("common_motion_chi2") is not None)
                    + ["DESI_RVS_matched"] * bool(values["public_DESI_DR1_RVS"])
                    + ["Cerny_spectra_matched"]
                    * bool(values["public_Cerny_2026_spectra"])
                    + ["prior_external_image_match"] * bool(native)
                    + ["SDSS_" + sd.get("state", "pending")]
                    + ["PS1_" + p1.get("state", "pending")]
                )
                if cmd_excess(p1):
                    counts["PS1_conditional_excess_ge3"] += 1
                if cmd_excess(sd):
                    counts["SDSS_conditional_excess_ge3"] += 1
                if cmd_excess(p1) and cmd_excess(sd):
                    counts["both_independent_conditional_excess_ge3"] += 1
                for b in "iz":
                    old = bands.get("prior", {}).get("bands", {}).get(b, {})
                    new = bands.get("data", {}).get(b, {})
                    for key in (
                        "comparisons",
                        "outliers",
                        "unique_contributors",
                        "repeat_comparisons",
                        "membership_weight",
                    ):
                        colours[b + "_saved_" + key] += old.get(key, 0)
                    for key in ("measured", "outliers", "unique_contributors", "p_sum"):
                        colours[b + "_refined_" + key] += new.get(key, 0)
                    original_unique.update((b, *s) for s in old.get("source_ids", []))
        r.update(values)
    literature_units = {
        r["statistical_unit"]
        for r in retained
        if r["science_novelty"] == "literature_match"
    }
    eligible_units = {
        r["statistical_unit"]
        for r in retained
        if r["common_automatic_selection"] == "passes_frozen_joint_criteria"
    }
    for r in retained:
        r["unit_contains_literature_compatible_mode"] = (
            r["statistical_unit"] in literature_units
        )
        r["unit_has_common_eligible_mode"] = r["statistical_unit"] in eligible_units
    assessable = [
        r for r in retained if not r["unit_contains_literature_compatible_mode"]
    ]
    rank = lambda r: (
        r["common_automatic_selection"] == "passes_frozen_joint_criteria",
        cmd_excess(r["independent_PS1_DR2_CMD"])
        or cmd_excess(r["independent_SDSS_DR18_CMD"]),
        float(r["drop3"] or 0),
        float(r["C_TS"] or 0),
    )
    visited = {}
    for r in sorted(assessable, key=rank, reverse=True):
        unit = r["statistical_unit"]
        if unit not in visited:
            visited[unit] = len(visited) + 1
        r["conditional_followup_rank"] = visited[unit]
    keys = list(dict.fromkeys(k for r in all_rows for k in r))
    for r in all_rows:
        for k in keys:
            r.setdefault(k, "")
    master = out / "science_master.csv"
    with master.open("w", newline="") as stream:
        w = csv.DictWriter(stream, fieldnames=keys, lineterminator="\n")
        w.writeheader()
        w.writerows(
            {
                k: (
                    json.dumps(v, ensure_ascii=False, allow_nan=False)
                    if isinstance(v, (dict, list))
                    else v
                )
                for k, v in r.items()
            }
            for r in all_rows
        )
    c = read_csv(master)
    assert len(c) == 407 and [r["number"] for r in c] == [r["number"] for r in all_rows]
    assert [
        (r["assessment"], r["human_notes"], r["human_confidence_archived"]) for r in c
    ] == [
        (r["assessment"], r["human_notes"], r["human_confidence_archived"])
        for r in read_csv(LABELS / "science_master.csv")
    ]
    archive_outliers = Counter()
    for file in (ARCHIVE / "evidence").glob("*.json"):
        evidence = read(file)
        archive_outliers["modes"] += 1
        archive_outliers.update(v["band"] for v in evidence["colour_outliers"])
    fit_checks = Counter()
    for r in retained:
        f = maybe(work / "objects" / (r["number"] + ".json"))
        if f.get("status") != "measured":
            continue
        a = f["conditional_backgrounds"][0]
        fit_checks["conditional_MV_available"] += bool(a.get("luminosity"))
        fit_checks["distance_or_radius_edge_mass_ge_0p45"] += (
            max(a["dm_edge_mass"], a["radius_edge_mass"]) >= 0.45
        )
        fit_checks["conditional_rh_lt_15pc"] += a["rh_pc"][1] < 15
        fit_checks["ellipticity_profile_evaluated"] += bool(a["conditional_shape_grid"])
    write_json(
        out / "analysis_summary.json",
        dict(
            frozen_label_sha256=sha(LABELS / "label_snapshot.json"),
            master_sha256=sha(master),
            all_positions=407,
            retained_noncontrols=161,
            physical_counting_units=len({v[0] for v in assoc_units.values()}),
            counts=counts,
            colour_comparisons=colours,
            archived_mode_outliers=archive_outliers,
            fit_checks=fit_checks,
            original_unique_source_band_pairs=len(original_unique),
            lvdb_version=LVDB_COMMIT,
            frozen_primary_colour_outlier_comparisons=sum(
                int(r["color_outlier_count"] or 0) for r in all_rows
            ),
            literature_compatible_counting_units=len(literature_units),
            provisional_eligible_nonliterature_counting_units=len(
                eligible_units - literature_units
            ),
            lvdb_source_count=len(refs),
            legacy_profiled_retained=sum(bool(r["profile_dm"]) for r in retained),
        ),
    )
    print(dict(counts), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("out", type=Path)
    main(**vars(p.parse_args()))
