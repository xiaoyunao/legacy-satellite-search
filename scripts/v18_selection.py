"""Derive stage counts without treating three skies as independent populations."""

import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import beta


def file_rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def write(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


STAGES = (
    "spatial",
    "A_joint",
    "C_fit",
    "C_in_domain",
    "C_joint_DM",
    "numerical",
    "two_background",
    "image",
    "matched_background",
    "available_postselection",
)


def main(work, out):
    accepted = Path(
        "results/v14/repeat_full/production_replay/statistics/accepted_trials.csv"
    )
    data = file_rows(accepted)
    assert len(data) == 144
    rows = []
    blank = []
    for r in data:
        filename = work / "replay" / f"{r['site']}-{int(r['trial']):02d}.json"
        record = json.loads(filename.read_text()) if filename.exists() else {}
        modes = record.get("modes", [])
        true = [m for m in modes if m["truth_position_match"]]
        good = [m for m in true if m["in_domain"]]
        stable = [m for m in good if m.get("common_numerical_pass")]
        dual = [m for m in stable if m.get("dual_pass")]
        im = [
            m
            for m in dual
            if m.get("image", {}).get("available")
            and m["image"].get("center_supported")
            and m["image"]["bands"] >= 4
            and m["image"]["suspect"] < 2
        ]
        bkg = [m for m in dual if (m.get("sky_N") or 0) >= 16 and m.get("sky_k") == 0]
        stages = dict(
            spatial=r["spatial"] == "True",
            A_joint=r["correct_mode_in_any_spatial_group"] == "True",
            C_fit=bool(true),
            C_in_domain=bool(good),
            C_joint_DM=any(m["truth_distance_match"] for m in good),
            numerical=bool(stable),
            two_background=bool(dual),
            image=bool(im),
            matched_background=bool(bkg),
            available_postselection=any(
                m.get("available_automatic_checks_pass") for m in dual
            ),
        )
        if not record:
            for k in STAGES[2:]:
                stages[k] = ""
        rows.append(
            dict(
                **{
                    k: r[k]
                    for k in (
                        "site",
                        "trial",
                        "latent_population_id",
                        "D_kpc",
                        "rh_pc",
                        "target_MV_proxy",
                        "realized_MV_proxy",
                        "N_exposed",
                        "N_used",
                    )
                },
                **stages,
                local_replay_available=bool(record),
                nonmatch_C_modes=len(modes) - len(true),
                mode_errors=sum(bool(m.get("unavailable")) for m in modes),
                later_checks_unreachable_without_upstream_pass=bool(record)
                and not dual,
            )
        )
    write(out / "saved_injections.csv", rows)
    for f in sorted((work / "replay").glob("*-blank.json")):
        r = json.loads(f.read_text())
        blank.append(
            dict(
                site=r["site"],
                blank_A_qualifying_groups=r["qualifying_groups"],
                blank_C_local_modes=len(r["modes"]),
                passing_available_postselection=sum(
                    m.get("available_automatic_checks_pass", False) for m in r["modes"]
                ),
            )
        )
    if blank:
        write(out / "blank_controls.csv", blank)
    tables = []
    cells = defaultdict(list)
    for r in rows:
        cells["target", r["site"], r["rh_pc"], r["target_MV_proxy"]].append(r)
        value = float(r["realized_MV_proxy"])
        group = (
            "M_V < -3"
            if value < -3
            else "-3 <= M_V < -2" if value < -2 else "M_V >= -2"
        )
        cells["realized", r["site"], r["rh_pc"], group].append(r)
    rng = np.random.default_rng(142812)
    for cell, trials in sorted(cells.items()):
        for k in STAGES:
            avail = [r[k] for r in trials if r[k] != ""]
            n = len(avail)
            if not n:
                continue
            m = sum(avail)
            lo = float(beta.ppf(0.025, m, n - m + 1)) if m else 0.0
            hi = float(beta.ppf(0.975, m + 1, n - m)) if m < n else 1.0
            tables.append(
                dict(
                    luminosity_grouping=cell[0],
                    site=cell[1],
                    rh_pc=cell[2],
                    luminosity_bin=cell[3],
                    stage=k,
                    count=m,
                    available=n,
                    total=len(trials),
                    lower=lo,
                    upper=hi,
                    interval="fixed-background exact marginal",
                )
            )
    write(out / "injection_intervals.csv", tables)
    pooled = {}
    for k in STAGES:
        eligible = [v for v in rows if v[k] != ""]
        pooled[k] = dict(detected=sum(v[k] for v in eligible), N=len(eligible))
        if len(eligible) == 144:
            trials = sorted({int(r["latent_population_id"]) for r in rows})
            sites = sorted({r["site"] for r in rows})
            arr = np.zeros((len(sites), len(trials)))
            for r in rows:
                arr[
                    sites.index(r["site"]), trials.index(int(r["latent_population_id"]))
                ] = r[k]
            idraw = rng.integers(0, len(trials), (4000, len(trials)))
            sdraw = rng.integers(0, len(sites), (4000, len(sites)))
            metric = arr[sdraw[:, :, None], idraw[:, None, :]].mean(axis=(1, 2))
            pooled[k]["crossed_bootstrap_interval"] = np.percentile(
                metric, [2.5, 97.5]
            ).tolist()
    common = [r for r in rows if r["available_postselection"] != "" and r["spatial"]]
    paired = dict(
        entered=len(common),
        admitted=sum(r["available_postselection"] for r in common),
        lost=sum(not r["available_postselection"] for r in common),
        outside_spatial_endpoint=sum(
            r["available_postselection"] == True and not r["spatial"] for r in rows
        ),
    )
    summary = dict(
        trials=144,
        paired_spatial_to_available_postselection=paired,
        local_replays=sum(r["local_replay_available"] for r in rows),
        stage_counts=pooled,
        blank=blank,
        injected_nonmatching_C_modes=sum(r["nonmatch_C_modes"] for r in rows),
        local_mode_errors=sum(r["mode_errors"] for r in rows),
        scope="Native saved CCD cases in three South PS1 backgrounds at 100 kpc. Local numerical and image criteria on saved blind groups within the native stamp; not a global environment or visual-selection model. Crossed intervals resample shared population IDs and selected fields; descriptive at only three skies.",
    )
    (out / "selection_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(pooled, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for x in ("work", "out"):
        p.add_argument(x, type=Path)
    main(**vars(p.parse_args()))
