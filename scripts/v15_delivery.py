"""Bind the three human releases to private measurements and export identity-free aggregates."""

from collections import Counter
from pathlib import Path
import json, shutil
import numpy as np
from ls_satsearch.run import read_csv, write_csv, write_json, sha
from scripts.v15_candidate import OUT, OLD, bindings, read
from scripts.v14_post_review import ROOT, verify
from scripts.v14_post_photometry import median
from scripts.v14_production_benchmarks import separation


def count(rs, k):
    return dict(Counter(r[k] for r in rs))


def main():
    dest = OUT / "delivery"
    pub = dest / "aggregate"
    priv = dest / "private"
    for p in (pub, priv, priv / "diagnostics"):
        p.mkdir(parents=True, exist_ok=True)
    nums = read(OUT / "shortlist_ids.json")
    join = read_csv(OUT / "joined.csv")
    grades = read_csv(OUT / "N_filled.csv")
    assert (
        [r["number"] for r in grades]
        == read(OLD / "new_review_ids.json")
        == [r["number"] for r in read(OLD / "additional_receipt.private.json")["sources"]]
    )
    inputs = {str(OLD / k): v["filled"] for k, v in read(OLD / "intake.json")["files"].items()}
    inputs.update(
        {
            str(OUT / "N_filled.csv"): read(OUT / "plan.json")["grade_sha"],
            str(OLD / "additional_review.pdf"): read(OUT / "plan.json")["pdf_sha"],
        }
    )
    for k, v in inputs.items():
        verify(Path(k), v)
    existing = {v["number"]: v for v in read_csv(OLD / "new_screen_summary.csv")}
    grades_by_num = {
        r["number"]: r
        for k in [OLD / "review.csv", OLD / "closure_review.csv", OUT / "N_filled.csv"]
        for r in read_csv(k)
    }
    catalog = {r["name"]: r for r in read_csv(ROOT / "census_comparison/known_recovery_summary.csv")}
    bound = bindings()
    ids = set(grades_by_num)
    assert len(join) == len(ids) == len({r["unit"] for r in join}) == 195
    cand = []
    tested = []
    pil = []
    short = []
    docs = [
        "# 候选科学卡片",
        "图表、编号与精确坐标仅限内部。各区间为固定星族、两种背景下的条件范围。全域显著性与独立确认仍需单独测量。",
    ]
    checks = []
    host = {r["number"]: r for r in read_csv(OUT / "host_models.csv")}
    by_id = {r["number"]: r for r in join}
    for r in join:
        n = r["number"]
        gr = grades_by_num[n]
        assert gr["assessment"] == r["assessment"]
        if n.startswith("N"):
            source = next(
                p for p in read(OLD / "additional_receipt.private.json")["sources"] if p["number"] == n
            )
            assert source["scan"] == r["scan_hash"] and source["membership"] == r["membership_hash"]
        loc = OUT / "local" / (n + ".json")
        r["baseline_disposition"] = r["disposition"]
        r["evidence_version"] = "review-science-v1"
        r["human_notes"] = gr.get("notes", "")
        r["human_confidence_archived"] = gr.get("confidence", "")
        if loc.exists():
            l = read(loc)
            failed = [k for k, v in l["checks"].items() if not v]
            r.update(
                failed_local_tests="|".join(failed),
                joint_depth=l["g_r_5sigma"],
                joint_seeing=l["seeing"],
                joint_sector_excess=l["dual_cmd_excess"],
                joint_sector_TS=l["dual_matched_TS"],
                bright_expected_fraction=l["expected_bright_fraction"],
                dual_bright_excess=l["bright_cmd_excess"],
                normalized_contaminants=l["matched_morphology"],
            )
            ch = dict(
                number=n,
                role=r["known_control"] or r["disposition"],
                **l["checks"],
                expected_bright_fraction=l["expected_bright_fraction"],
                **{
                    "value_" + k: r.get(k)
                    for k in (
                        "drop3",
                        "neff",
                        "coverage",
                        "brighter_TS",
                        "matched_TS",
                        "matched_cmd_excess",
                        "matched_extended_excess",
                    )
                },
            )
            checks.append(ch)
        r["science_state"] = "human_rejected" if r["assessment"] == "0" else r["disposition"]
        if n in host:
            r["host_likelihood"] = host[n]
        sky = OUT / "joint" / (n + ".json")
        if sky.exists():
            q = read(sky)
            p = q["tail"]
            is_supported = (
                q["N"] >= 16
                and q["k"] == 0
                and r["joint_sector_TS"] >= 4
                and r["dual_bright_excess"] > 0
                and r["joint_sector_excess"] > 0
            )
            state = (
                "locally_supported"
                if is_supported
                else "competing_control" if (q["k"] or 0) > 0 else "limited_control_or_sector"
            )
            r.update(
                science_state=state,
                dual_N=q["N"],
                dual_k=q["k"],
                conditional_tail=p,
                dual_rejected=q["rejected"],
            )
            tested.append(dict(batch=r["batch"], state=state, N=q["N"], k=q["k"], tail=p))
        pc = OUT / "pilot" / (n + ".json")
        if pc.exists():
            p = read(pc)
            pil.append(
                dict(
                    number=n,
                    gN=p["g_only"]["N"],
                    gk=p["g_only"]["k"],
                    grN=p["N"],
                    grk=p["k"],
                    role=r["known_control"] or r["disposition"],
                )
            )
        if n not in nums["chosen"]:
            continue
        u = read(OUT / "cards" / (n + ".json"))
        ext = read(OUT / "extended" / (n + ".json"))
        assert u["lum_version"] == 2
        v = u["best"][0]
        dl = u["profile"]
        mw = u["lum"]
        z = np.asarray(u["z_pull"])
        associations = sorted(
            (separation(u["ra"], u["dec"], float(t["ra_deg"]), float(t["dec_deg"])), name)
            for name, t in catalog.items()
        )
        notes = []
        if n in host:
            notes.append("宿主外翼，需要同距离速度或金属丰度区分")
        if u["native_bad"] or u["nearest_arcsec_min"] < 1.5:
            notes.append("近邻或残差，需要更好 seeing 的独立图像")
        if (abs(z) > 3).sum():
            notes.append("存在偏离 gr 预测的 z 成员，需要独立多带测光")
        if u["boundary"]:
            notes.append("最佳中心或形状/距模达到局部网格边缘")
        if not notes:
            notes.append("优先深双带成像，检验更暗的共同主序")
        name = associations[0][1]
        depth_ok = mw.get("bright_expected_members", 0)
        caution = bool(
            n in host
            or u["native_bad"] >= 2
            or (len(z) > 0 and (abs(z) > 3).mean() > 0.25)
            or ext["N"] < 16
            or ext["k"] != 0
        )
        tier = "alternative_explanation_priority" if caution else "deep_imaging_priority"
        if not mw:
            notes.append("跨通带轨道节点不对应，未给 V 光度")
        rec = dict(
            number=n,
            batch=r["batch"],
            priority=tier,
            ra_deg=u["ra"],
            dec_deg=u["dec"],
            dm=v["dm"],
            distance_kpc=u["distance_kpc"],
            rh_arcmin=v["rh"],
            rh_pc=u["rh_pc"],
            background_DM=[a["dm"] for a in u["best"]],
            joint_profile=dl,
            discovery_DM=r["seed_dm"],
            original_C=r["C_TS"],
            drop3=r["drop3"],
            bright_TS=r["brighter_TS"],
            N=ext["N"],
            k=ext["k"],
            tail=ext["tail"],
            MV=mw.get("MV"),
            muV=mw.get("muV"),
            bright_expected_members=depth_ok,
            grid_boundary=u["boundary"],
            integration_relative_delta=max(b["quadrature"] for b in u["best"]),
            membership_sha=u["member_sha"],
            member_path=str(OUT / "members" / (n + ".npz")),
            native_gr_path=str(OUT / "images" / (n + ".json")),
            z_path=str(OUT / "z" / (n + ".json")),
            major_members=u["members_requested"],
            bound=u["members_bound"],
            contribution=u["covered_fraction"],
            suspect_gr_bands=u["native_bad"],
            z_measured=len(z),
            z_abs_gt3=int((abs(z) > 3).sum()),
            nearest_arcsec=u["nearest_arcsec_min"],
            nearest_known=name,
            known_sep_arcmin=associations[0][0],
            host_diagnostic=host.get(n),
            interpretation="；".join(notes),
        )
        r["expanded_science"] = rec
        r["science_state"] = tier
        short.append(rec)
        shutil.copyfile(OUT / "cards" / (n + ".png"), priv / "diagnostics" / (n + ".png"))
        docs.extend(
            [
                "",
                f"## {n}　{tier}",
                f"ICRS ({u['ra']:.6f}, {u['dec']:.6f})；距模 {v['dm']:.2f}，距离 {u['distance_kpc']:.1f} kpc，圆化半光半径 {u['rh_pc']:.1f} pc。两种背景的距模范围 {dl[0]['dm']} / {dl[1]['dm']}，物理半径范围 {dl[0]['rh_pc']} / {dl[1]['rh_pc']} pc。",
                f"真实背景 {ext['k']}/{ext['N']} 超越，删前三源 TS {r['drop3']}。主要贡献源 {u['members_bound']}/{u['members_requested']} 已定位，占累计对数似然增量 {u['covered_fraction']:.1%}；可疑 gr 波段图块 {u['native_bad']}。最近邻 {u['nearest_arcsec_min']:.2f}″。",
                f"条件 Johnson V 绝对星等（16/50/84%）{mw.get('MV')}，平均半光面亮度 {mw.get('muV')} mag arcsec⁻²。亮端有效成员期望 {depth_ok:.1f}。{rec['interpretation']}。",
                f"逐源与原生图像留在 NERSC：`{rec['native_gr_path']}`。",
                f"![{n} CMD、空间、Hess 与径向分布](diagnostics/{n}.png)",
            ]
        )
    pairs = [
        r for r in read_csv(OLD / "private_duplicates.csv") if r["first"] in ids and r["second"] in ids
    ]
    assert len(short) == 10 and len(tested) == 81 and len(checks) == 117
    write_csv(priv / "science_master.csv", join)
    write_csv(priv / "shortlist.csv", short)
    write_csv(priv / "local_tests.csv", checks)
    write_csv(priv / "pilot.csv", pil)
    write_csv(priv / "near_pairs.csv", pairs)
    (priv / "cards.md").write_text("\n\n".join(docs) + "\n")
    write_json(
        priv / "intake_receipt.json",
        dict(
            inputs=inputs,
            master=sha(priv / "science_master.csv"),
            identity_binding=sha(OLD / "additional_receipt.private.json"),
            membership_rule="original run; compare shared member sets and DM after positional association",
            science_version="review-science-v1",
        ),
    )
    for f in ["missing_fits.csv", "fallback.csv"]:
        shutil.copy(OUT / "entry" / f, priv / f)
    shutil.copy(OUT / "host_models.csv", priv)
    shutil.copy(OUT / "population.csv", pub)
    shutil.copy(OUT / "entry/summary.json", pub / "entry.json")
    groups = []
    for batch in ["main", "addition", "N"]:
        part = [r for r in tested if r["batch"] == batch]
        groups.append(
            dict(
                batch=batch,
                positions=len(part),
                N_ge16=sum(r["N"] >= 16 for r in part),
                zero_exceedance=sum(r["N"] >= 16 and r["k"] == 0 for r in part),
                science=count(part, "state"),
            )
        )
    oldlimited = [r for r in checks if r["role"] == "limited_local_evidence"]

    summary = dict(
        version="review-science-v1",
        baseline="dr11-a-discovery-v1",
        labels=len(join),
        retained=sum(r["assessment"] == "1" for r in join),
        units=len(ids),
        duplicates=sum(r["matching"] == "True" for r in pairs),
        close_pairs=len(pairs),
        known_positive_controls=2,
        measured_joint=len(tested),
        joint_groups=groups,
        shortlisted=len(short),
        shortlist_summary=count(short, "priority"),
        major_members=sum(r["major_members"] for r in short),
        bound=sum(r["bound"] for r in short),
        combined_gr_residual_flags=sum(r["suspect_gr_bands"] for r in short),
        measured_z=sum(r["z_measured"] for r in short),
        z_abs_gt3=sum(r["z_abs_gt3"] for r in short),
        V_models=sum(bool(r["MV"]) for r in short),
        max_best_integral_change=max(r["integration_relative_delta"] for r in short),
        limited=len(oldlimited),
        failed_tests={k: sum(not r[k] for r in oldlimited) for k in read(OUT / "local/65.json")["checks"]},
        all_states=count(join, "science_state"),
        pilot_matched_changes=sum((p["gN"], p["gk"]) != (p["grN"], p["grk"]) for p in pil),
        n_pilot=len(pil),
        pilot_negative=[
            {k: v for k, v in p.items() if k not in ("number", "role")}
            for p in pil
            if p["number"] == "N140"
        ],
        known_test_values=[
            {k: v for k, v in r.items() if k != "number"} for r in checks if r["role"].startswith("DELVE")
        ],
        host_UMi={k: v for k, v in host["65"].items() if k != "number"},
        host_UMi_control={k: read(OUT / "joint/65.json")["host_matched"][k] for k in ("N", "k", "tail")},
        candidate_confirmations=0,
    )
    write_json(pub / "summary.json", summary)
    write_csv(
        pub / "shortlist_anonymous.csv",
        [
            {
                k: r[k]
                for k in [
                    "dm",
                    "distance_kpc",
                    "rh_arcmin",
                    "rh_pc",
                    "MV",
                    "muV",
                    "major_members",
                    "k",
                    "N",
                    "priority",
                    "grid_boundary",
                ]
            }
            for r in sorted(short, key=lambda v: v["distance_kpc"])
        ],
    )


if __name__ == "__main__":
    main()
