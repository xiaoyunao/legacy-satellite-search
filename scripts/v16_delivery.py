"""Publish the object-grain scientific table, its private reader and identity-free aggregates."""

from collections import Counter, defaultdict
import html
import json
import shutil
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr
from ls_satsearch.run import read_csv, write_csv, write_json, sha
from scripts.v15_candidate import read, OUT as V1, OLD
from scripts.v16_entry import OUT
from scripts.v14_post_controls import clean


def table_json(v):
    return json.dumps(v, ensure_ascii=False, separators=(",", ":"))


def recommendation(r):
    state = r["science_state"]
    if r["number"] == "65":
        return "在同一宿主椭圆半径取得深双带 CMD 与成员速度或金属丰度，比较两个距模的转折点和更暗主序。"
    if state == "host_environment_unresolved":
        return "将原生 gr 模型残差、宿主等光度线和候选贡献源叠合，检验更好视宁度下是否分解为独立点源。"
    if state == "known_positive_control":
        return "保留为稀疏已知系统流程对照。"
    if r.get("followup_priority") == "reconsider_changed_evidence":
        return "查看同一位置新增距离模式的成员、双背景及原生 gr 残差；比较此次分支和原先被否决的模式。"
    if r["number"] in ("70", "110", "112"):
        return "叠合核心贡献源与宿主星系光度轮廓、gr 建模残差，检验改善视宁度后这些贡献源是否仍为独立点源。"
    if r.get("assessment") == "0":
        return "保留原人工否决。仅对有新独立成员或实质不同距离分支的位置复议。"
    if state == "limited_local_evidence":
        return "结合本行未通过的局部测试和亮限预计剩余比例，检验新增暗主序是否仍在同一中心聚集。"
    if state in ("limited_control_or_sector", "competing_control", "control_or_background_limited"):
        return "在相同双带深度、视宁度和背景结构下复现原 45 点统计量，并比较目标和控制的核心 CMD。"
    return "在所列 gr 深度和视宁度下检验同中心、同距模的更暗主序。若新增暗星沿背景分布或解析成星系碎片，恒星系统解释减弱。"


def parameters(r, e):
    c = e["measured"]
    v = c["best"][0]
    r.update(
        profile_dm=v["dm"],
        profile_deg=[c["ra"], c["dec"]],
        distance_kpc=c["distance_kpc"],
        radius_arcmin=v["rh"],
        radius_pc=c["rh_pc"],
        in_refined_domain=3 <= c["rh_pc"] <= 30 and 16.5 <= v["dm"] <= 20.75,
        conditional_MV=c["lum"]["MV"],
        conditional_muV=c["lum"]["muV"],
        model_bright_members=c["lum"]["bright_expected_members"],
        profile_ranges_two_backgrounds=c["profile"],
        profile_bests=c["best"],
        profile_member_hash=c["member_sha"],
        profile_distance_ranges_kpc=[[10 ** ((a - 10) / 5) for a in h["dm"]] for h in c["profile"]],
        residual_gr_band_count=c["native_bad"],
        close_neighbor_arcsec=c["nearest_arcsec_min"],
        membership_contributors=c["members_bound"],
        boundary_test=c.get("extension"),
        template_tests=e["templates"],
        split_magnitude_cmd=e["split_cmd"],
        passband_counts=e["colour_counts"],
        color_outlier_count=len(e["colour_outliers"]),
        outliers_with_neighbor_within_seeing=sum(z["neighbor_within_seeing"] for z in e["colour_outliers"]),
        primary_characterization_mode=e["number"],
        native_evidence=f"evidence/{e['number']}.json",
        old_profile_hash=e["card_sha"],
        seeing_gr=e["seeing_current"],
    )
    flagged = e["colour_outliers"]
    r["colour_outlier_context"] = {
        b: dict(
            count=sum(z["band"] == b for z in flagged),
            close=sum(z["neighbor_within_seeing"] for z in flagged if z["band"] == b),
            strong_gr_residual=sum(
                any(
                    (v := z["gr_image"].get(g))
                    and v["fractional_abs_residual"] > 0.5
                    and v["rms_residual_noise"] > 2
                    for g in "gr"
                )
                for z in flagged
                if z["band"] == b
            ),
        )
        for b in "iz"
    }
    if flagged:
        stars = read(Path(e["prior_source"]) / "images" / (e["number"] + ".json"))["sources"]
        ranks = {tuple(s["id"]): i for i, s in enumerate(sorted(stars, key=lambda s: -s["p"]), 1)}
        r["colour_outlier_contributor_ranks"] = {
            b: [ranks[tuple(s["id"])] for s in flagged if s["band"] == b] for b in "iz"
        }
    if e["host"]:
        r["host_two_dm"] = e["host"]
    for k in (
        "turnoff_gr",
        "target_limits_gr",
        "expected_selected_now",
        "expected_resolved_to_target",
        "target_seeing_arcsec",
    ):
        r[k] = e[k]


def reader(dest, rows, pending, *, release_panel=None):
    esc = lambda x: html.escape(str(x), quote=True)

    def fmt(x):
        if isinstance(x, float):
            return f"{x:.3g}"
        if isinstance(x, (dict, list)):
            return table_json(x)
        return str(x)

    def val(r, k):
        x = r.get(k)
        return esc(fmt(x)) if x not in ("", None) else "—"

    rows = sorted(
        rows,
        key=lambda r: (
            r["followup_priority"] != "deep_imaging_priority",
            r["number"] != "65",
            r["science_state"] != "locally_supported",
            r["number"],
        ),
    )
    index = []
    cards = []
    for r in rows:
        n = esc(r["number"])
        index.append(
            f'<tr><td><a href="#obj-{n}">{n}</a></td><td>{val(r,"assessment")}</td><td>{val(r,"science_state")}</td><td>{val(r,"followup_priority")}</td><td>{val(r,"distance_kpc")}</td><td>{val(r,"radius_pc")}</td></tr>'
        )
        groups = [
            (
                "来源与判断",
                (
                    "catalog_disposition",
                    "qualifying_branches",
                    "omission_paths",
                    "batch",
                    "unit",
                    "discovery_route",
                    "assessment",
                    "human_notes",
                    "science_state",
                    "followup_priority",
                    "initial_draw_probability",
                    "conditional_display_probability",
                    "sampling_scope",
                    "historical_alternative_checks",
                    "new_branch_evidence",
                    "alternate_measurements",
                ),
            ),
            (
                "发现与原局部拟合",
                (
                    "ra_deg",
                    "dec_deg",
                    "A_score",
                    "dm",
                    "rh_arcmin",
                    "C_TS",
                    "drop3",
                    "neff",
                    "coverage",
                    "detections",
                    "saved_unit_C_modes",
                    "alternative_C_dm_rh_TS",
                    "registered_unit_modes",
                    "mode_index",
                ),
            ),
            (
                "星族、距离与结构",
                (
                    "primary_characterization_mode",
                    "profile_dm",
                    "distance_kpc",
                    "radius_pc",
                    "in_refined_domain",
                    "conditional_MV",
                    "conditional_muV",
                    "profile_distance_ranges_kpc",
                    "profile_ranges_two_backgrounds",
                    "boundary_test",
                    "template_tests",
                ),
            ),
            (
                "背景与成员",
                (
                    "dual_N",
                    "dual_k",
                    "negative_control_N",
                    "negative_control_k",
                    "joint_sector_TS",
                    "failed_local_tests",
                    "bright_expected_fraction",
                    "model_bright_members",
                    "split_magnitude_cmd",
                    "residual_gr_band_count",
                    "characterization_cautions",
                    "colour_pull_dm",
                    "colour_model_reference",
                    "passband_counts",
                    "color_outlier_count",
                    "colour_outlier_context",
                    "colour_outlier_contributor_ranks",
                    "outliers_with_neighbor_within_seeing",
                    "environment",
                    "nearest_known",
                    "nearest_known_rh",
                    "known_dm",
                    "sga_radius",
                    "component_environment_state",
                    "host_likelihood",
                    "host_two_dm",
                    "host_same_gr_sample",
                    "profile_member_hash",
                ),
            ),
            (
                "下一项判别实验",
                (
                    "turnoff_gr",
                    "target_limits_gr",
                    "target_seeing_arcsec",
                    "expected_selected_now",
                    "expected_resolved_to_target",
                    "next_observation",
                ),
            ),
        ]
        details = "".join(
            "<h3>"
            + label
            + "</h3><dl>"
            + "".join(f"<dt>{esc(k)}</dt><dd>{val(r,k)}</dd>" for k in ks if r.get(k) not in (None, ""))
            + "</dl>"
            for label, ks in groups
        )
        image = (
            f'<img loading="lazy" src="figures/{n}.png" alt="空间、CMD、背景扣除 Hess 与径向星密度">'
            if (dest / "figures" / (r["number"] + ".png")).exists()
            else ""
        )
        cards.append(
            f'<article id="obj-{n}"><h2>{n} · {val(r,"science_state")}</h2>{image}{details}<p><a href="#list">返回目录</a></p></article>'
        )
    reviews = [
        r for r in rows if r["followup_priority"] in ("new_evidence_review", "reconsider_changed_evidence")
    ]
    review_links = " ".join(f'<a href="#obj-{esc(r["number"])}">{esc(r["number"])}</a>' for r in reviews)
    review_panel = f'<section id="review"><h2>本轮需要判断的证据</h2><p>{len(reviews)} 个位置。新增且通过同规格检验的位置与原否决但证据有实质变化的位置各自保留原始判断字段。</p><p>{review_links}</p></section>'
    if release_panel is not None:
        review_panel = ""
    if pending:
        review_panel += (
            "<section><h2>原生证据仍不足的模式</h2><p>下列种子仍在冻结库存内。其缺项不计作候选或人工否决。</p><ul>"
            + "".join(
                f'<li>{esc(r["branch"])} · {esc(r["branch_status"])} · {esc(r["detection"])}</li>'
                for r in pending
            )
            + "</ul></section>"
        )
    page = (
        """<!doctype html><html lang="zh"><meta charset="utf-8"><title>DR11 候选科学主表</title><style>body{font:16px/1.5 system-ui,sans-serif;max-width:1100px;margin:2em auto;padding:0 1em;color:#182329}table{border-collapse:collapse}td,th{padding:.35em .65em;border-bottom:1px solid #ddd;text-align:left}article{border-top:2px solid #245970;margin-top:3em}img{max-width:min(700px,100%)}dl{display:grid;grid-template-columns:minmax(9em,28%) 1fr;gap:.3em}dd{margin:0;overflow-wrap:anywhere}dt{overflow-wrap:anywhere;color:#344e5b}a{color:#075c81}</style><h1>DR11 候选科学主表</h1><p>用页面查找原主册、S 或 N 编号。新增分支保留独立编号，空白人工标签表示尚未经判读。<a href="science_master.csv">下载同一主表</a> · <a href="#review">本轮需要判断的证据</a></p><p>距模、半径范围为双背景条件下 ΔTS ≤ 2.3 的离散网格包络。Mᵥ 为模型条件下的 16、50、84 百分位。N、k 绑定原 45 点匹配天空检验。理想可见星数依赖星族及亮成员归一化，远期观测需实测分类完备度。</p><table id="list"><tr><th>编号</th><th>原判断</th><th>科学状态</th><th>观测优先级</th><th>D/kpc</th><th>圆化半径/pc</th></tr>"""
        + "".join(index)
        + "</table>"
        + review_panel
        + "".join(cards)
        + "</html>"
    )
    if release_panel is not None:
        a = page.index("<p>", page.index("</h1>"))
        b = page.index("<table", a)
        page = page[:a] + release_panel + page[b:]
    (dest / "index.html").write_text(page)


def main():
    dest = OUT / "delivery/private"
    pub = OUT / "delivery/public"
    (dest / "figures").mkdir(parents=True, exist_ok=True)
    pub.mkdir(parents=True, exist_ok=True)
    rows = read_csv(V1 / "delivery/private/science_master.csv")
    intake = read(V1 / "delivery/private/intake_receipt.json")
    for path, h in intake["inputs"].items():
        assert sha(Path(path)) == h
    forms = {
        r["number"]: r
        for name in ("review.csv", "closure_review.csv", "N_filled.csv")
        for r in read_csv((V1 if name == "N_filled.csv" else OLD) / name)
    }
    assert len(forms) == len(rows) == 195
    for r in rows:
        form = forms[r["number"]]
        assert (r["assessment"], r["human_notes"], r["human_confidence_archived"]) == (
            form["assessment"],
            form.get("notes", ""),
            form.get("confidence", ""),
        )
    by_number = {r["number"]: r for r in rows}
    short = {r["number"]: r for r in read_csv(V1 / "delivery/private/shortlist.csv")}
    old = Counter((r["batch"], r["assessment"]) for r in rows)
    assert len(rows) == 195 and len(by_number) == 195 and sum(r["assessment"] == "1" for r in rows) == 115
    from scripts.v14_post_review import DOUBLE

    registration = DOUBLE / "registration.json"
    grade_draw = {str(p["number"]): p for p in read(registration)["main"]}
    reg_receipt = (
        Path.home() / "projects/legacy-satellite-search/releases/v14-final-4-metadata/archive_receipt.json"
    )
    assert sha(registration) == read(reg_receipt)["registration_sha256"]
    fallback = defaultdict(list)
    for a in read_csv(V1 / "entry/fallback.csv"):
        fallback[a["representative"]].append(a)
    seed_inventory = {r["key"]: r for r in read_csv(OUT / "inventory.csv")}
    routes = {
        "main": "首次优先与分层抽样",
        "addition": "补入已扫描的强联合模式",
        "N": "回查被环境或旧尺度条件分流的模式",
    }
    for r in rows:
        n = r["number"]
        r.update(
            followup_priority=short.get(n, {}).get("priority", ""),
            discovery_route=routes[r["batch"]],
            original_science_state=r["science_state"],
            alternate_measurements=[],
        )
        r["historical_alternative_checks"] = fallback.get(n, [])
        if r["batch"] == "main":
            g = grade_draw[n]
            r.update(
                initial_draw_probability=g["initial_pi"],
                conditional_display_probability=g["conditional_pi"],
                sampling_scope="frozen main draw followed by conditional display sampling",
            )
        else:
            r["sampling_scope"] = "deterministic admission within the registered supplementary route"
        if n in short:
            r.update(science_state="locally_supported", historic_priority_measurement=short[n])
        if n == "65" and (OUT / "host_fixed_sample.json").exists():
            r["host_same_gr_sample"] = read(OUT / "host_fixed_sample.json")
        if n == "N140":
            q = read(V1 / "pilot/N140.json")
            r.update(negative_control_N=q["N"], negative_control_k=q["k"])
        if r["assessment"] == "0" and r["science_state"] != "human_rejected":
            r["science_state"] = "human_rejected"
    branch_by = {r["number"]: r for r in read(OUT / "branch_bindings.json")}
    ass = read(OUT / "physical_branches.json")
    for v in ass:
        n = v["number"]
        k = v["object"]
        b = branch_by[n]
        o = read(OUT / "branches/outcomes" / (n + ".json"))
        m = read(OUT / "branches/measurements" / (n + ".json"))
        z = b["mode"]
        if k not in by_number:
            r = dict(
                number=k,
                batch="inventory",
                assessment="",
                human_notes="",
                human_confidence_archived="",
                unit=b["unit"],
                detections="|".join(b["detections"]),
                scan_hash=b["scan_hash"],
                A_score=z.get("discovery_score", seed_inventory.get(n, {}).get("score")),
                sampling_scope="enumerated eligible registered discovery modes",
                membership_hash=b["member_hash"],
                discovery_route="冻结发现记录的独立局部模式",
                ra_deg=z["fit_ra_deg"],
                dec_deg=z["fit_dec_deg"],
                dm=z["fit_dm"],
                rh_arcmin=z["fit_rh_arcmin"],
                C_TS=z["ts"],
                drop3=m["drop3"],
                neff=m["neff"],
                coverage=m["coverage"],
                dual_N=o["sky"]["N"],
                dual_k=o["sky"]["k"],
                science_state=o["state"],
                followup_priority="new_evidence_review",
                alternate_measurements=[],
                environment=b["environment"],
            )
            rows.append(r)
            by_number[k] = r
        r = by_number[k]
        r["alternate_measurements"].append(
            dict(
                branch=n,
                detection=b["detections"],
                member_hash=b["member_hash"],
                mode_DM=z["fit_dm"],
                mode_rh=z["fit_rh_arcmin"],
                sky_N=o["sky"]["N"],
                sky_k=o["sky"]["k"],
                state=o["state"],
            )
        )
        if (OUT / "evidence" / (n + ".json")).exists():
            extra = {}
            parameters(extra, read(OUT / "evidence" / (n + ".json")))
            r["alternate_measurements"][-1]["characterization"] = extra
        if k != n and r.get("assessment") == "0":
            r["new_branch_evidence"] = "物理位置与原否决项相合，新的局部证据另列。"
    # Retrieve per-object results, with a private pointer for additional parameter modes.
    missing = []
    for r in rows:
        n = r["number"]
        selected = n
        if r["batch"] == "inventory":
            measured_modes = [a for a in r["alternate_measurements"] if "characterization" in a]
            if measured_modes:
                best = max(measured_modes, key=lambda a: (a["sky_N"], a["branch"] == n, a["branch"]))
                selected = best["branch"]
                r.update(
                    dual_N=best["sky_N"], dual_k=best["sky_k"], environment=branch_by[selected]["environment"]
                )
        path = OUT / "evidence" / (selected + ".json")
        if path.exists():
            e = read(path)
            parameters(r, e)
            if r["batch"] == "inventory":
                g = r["environment"]
                host = not clean(g)
                r["science_state"] = "host_environment_unresolved" if host else "locally_supported"
                r["followup_priority"] = "host_comparison" if host else "new_evidence_review"
            shutil.copyfile(
                Path(e["source"]) / "cards" / (selected + ".png"), dest / "figures" / (n + ".png")
            )
        else:
            pred = OUT / "predictions" / (n + ".json")
            if pred.exists():
                r.update(read(pred))
            if r["science_state"] == "locally_supported":
                missing.append(n)
        if (
            r["batch"] == "inventory"
            and r["science_state"] == "matched_sky_supported"
            and "radius_pc" not in r
        ):
            r["science_state"] = "joint_local_checks_limited"
        if r["batch"] == "inventory" and "turnoff_gr" not in r:
            # Question and conditional target for newly retained branches with too few controls.
            from scripts.v14_post_review import DATA
            from ls_satsearch.search import load_isochrone

            b = branch_by[n]
            scan = read(b["scan"])
            cfg = scan["config"]
            tmpl = DATA / "resources" / cfg["isochrone"]
            assert sha(tmpl) == scan["model_sha256"]
            header = next(l[1:].split() for l in open(tmpl) if "M_ini" in l and "int_IMF" in l)
            stages = np.loadtxt(tmpl, usecols=[header.index("stage" if "stage" in header else "label")])
            mag, imf, _ = load_isochrone(tmpl)
            ms = np.flatnonzero((stages >= 0) & (stages < 2))
            dm = float(b["mode"]["fit_dm"])
            turn = ms[np.argmin((mag[:, 0] - mag[:, 1])[ms])]
            limits = np.array([cfg["g_max"], cfg["r_max"]])
            goal = np.maximum(mag[turn] + dm + 1, limits + 1)
            now = float(b["mode"]["richness"]) * float(b["mode"]["profile_integral"])
            m = read(OUT / "branches/measurements" / (n + ".json"))
            see = [m["conditions"][k][0] for k in ("PSFSIZE_G", "PSFSIZE_R")]
            r.update(
                turnoff_gr=(mag[turn] + dm).tolist(),
                target_limits_gr=goal.tolist(),
                target_seeing_arcsec=min([1.0] + [0.7 * z for z in see if z]),
                expected_selected_now=now,
                expected_resolved_to_target=now
                * imf[(mag + dm <= goal).all(1)].sum()
                / imf[(mag + dm <= limits).all(1)].sum(),
                forecast_scope="conditional original fit; uncorrected for classification and blending",
            )
        r["mode_index"] = "mode_status.csv / " + r["unit"]
        if r["batch"] == "inventory":
            g = r["environment"]
            env_flag = not clean(g)
            if env_flag:
                r["component_environment_state"] = r["science_state"]
                r["science_state"] = "host_environment_unresolved"
                r["followup_priority"] = "host_comparison"
            elif r["science_state"] != "locally_supported":
                r["followup_priority"] = "improve_local_evidence"
        if r.get("assessment") == "0" and any(
            "characterization" in alt for alt in r["alternate_measurements"]
        ):
            r["followup_priority"] = "reconsider_changed_evidence"
        if "radius_pc" in r:
            cautions = []
            if r["residual_gr_band_count"] >= 2:
                cautions.append("native gr model residuals")
            if r["outliers_with_neighbor_within_seeing"]:
                cautions.append("colour outlier with close neighbour")
            if r["boundary_test"] and r["boundary_test"]["remaining_faces"]:
                cautions.append("finite profile boundary")
            if not r["in_refined_domain"]:
                cautions.append("refined fit outside entry domain")
            r["characterization_cautions"] = cautions
        r["next_observation"] = recommendation(r)
    assert not missing, missing
    for r in rows:
        # Carry all local modes under the stable unit and expose the exact raw association keys.
        r["mode_index_file"] = "mode_status.csv"
        r["null_statistic"] = (
            "45-node local optimization; compare only with matched controls under identical optimization"
        )
        if r.get("profile_dm") is not None:
            r["parameter_statistic"] = (
                "fixed aperture; two background densities; original 9 centres x 9 DM x 7 radii with touched-face extensions"
            )
    assert Counter((r["batch"], r["assessment"]) for r in rows if r["batch"] != "inventory") == old
    ledger = read_csv(OUT / "mode_ledger.csv")
    outcomes = {r["number"]: r for f in (OUT / "branches/outcomes").glob("*.json") for r in [read(f)]}
    for r in ledger:
        if r["outcome"] == "branch_local_test":
            o = outcomes.get(r["branch"])
            r["branch_status"] = o["state"] if o else "pending_measurement"
    inv = read_csv(OUT / "inventory.csv")
    prior_diagnostics = {
        (r["detection"], float(r["rank"])): r for r in read_csv(V1 / "entry/missing_fits.csv")
    }
    comparisons = []
    added_records = set()
    for k in inv:
        path = OUT / "fits" / (k["key"] + ".json")
        orig = prior_diagnostics.get((k["detection"], float(k["peak_rank"])))
        f = read(path) if path.exists() else {}
        if orig:
            comparisons.append(
                dict(
                    detection=k["detection"],
                    rank=k["peak_rank"],
                    prior_status=orig["status"],
                    prior_drop3=orig.get("drop3"),
                    frozen_grid_state=k["state"],
                    full_field_state=f.get("numeric"),
                    full_field_drop3=f.get("mode", {}).get("C_refit_TS_without_top3"),
                )
            )
        if f.get("mode"):
            added_records.add(k["detection"])
        if f and f["numeric"] != "passes_pending_image":
            ledger.append(
                dict(
                    detection=k["detection"],
                    unit=k["unit"],
                    rank=k["peak_rank"],
                    origin="new",
                    branch=k["key"],
                    member_hash=f.get("member_hash", ""),
                    dm=f.get("mode", {}).get("fit_dm"),
                    rh=f.get("mode", {}).get("fit_rh_arcmin"),
                    failures="|".join(f.get("failures", [])),
                    outcome=f["numeric"],
                )
            )
    write_csv(OUT / "diagnostic_crosswalk.csv", comparisons)
    write_csv(OUT / "mode_status.csv", ledger)
    keys = {(r["detection"], float(r["peak_rank"])): r for r in inv}
    assert len(keys) == len(inv)
    all_seeds = read_csv(V1 / "seed_status.private.csv")
    for r in all_seeds:
        r["final_state"] = r["current"]
        if r["current"] != "not_attempted":
            continue
        k = keys[r["detection"], float(r["peak_rank"])]
        r["final_state"] = k["state"]
        z = OUT / "fits" / (k["key"] + ".json")
        if z.exists():
            r["final_state"] = read(z)["numeric"]
        r["new_mode_key"] = k["key"]
    write_csv(OUT / "seed_terminal.csv", all_seeds)
    grouped = defaultdict(list)
    modes = defaultdict(list)
    for r in all_seeds:
        grouped[r["detection"]].append(r["final_state"])
    for r in ledger:
        modes[r["detection"]].append(r["outcome"])
    rec = read_csv(V1 / "record_status.private.csv")
    for r in rec:
        r.update(
            seed_counts=table_json(dict(Counter(grouped[r["detection"]]))),
            mode_counts=table_json(dict(Counter(modes[r["detection"]]))),
        )
    open_states = {
        "missing_verified_membership",
        "pending_measurement",
        "pending_native_image",
        "pending_input_or_measurement",
        "unassessable_native_center",
    }
    open_records = {r["detection"] for r in ledger if r.get("branch_status", r["outcome"]) in open_states}
    for r in rec:
        r["entry_complete"] = r["detection"] not in open_records
    write_csv(OUT / "record_terminal.csv", rec)
    assert len(rec) == 10356 and len(all_seeds) == 22908

    def serial(r):
        return {k: table_json(v) if isinstance(v, (dict, list)) else v for k, v in r.items()}

    unit_modes = defaultdict(list)
    for mode in ledger:
        unit_modes[mode["unit"]].append(
            {
                k: mode.get(k, "")
                for k in (
                    "detection",
                    "rank",
                    "dm",
                    "rh",
                    "branch",
                    "outcome",
                    "branch_status",
                    "alias",
                    "physical_alias",
                )
                if mode.get(k, "") != ""
            }
        )
    for r in rows:
        r["registered_unit_modes"] = unit_modes[r["unit"]]
    write_csv(dest / "science_master.csv", [serial(r) for r in rows])
    reader(
        dest,
        rows,
        [
            dict(r, branch_status=r.get("branch_status", r["outcome"]))
            for r in ledger
            if r.get("branch_status", r["outcome"]) in open_states
        ],
    )
    measured = [r for r in rows if "radius_pc" in r]
    original = [r for r in measured if r["batch"] != "inventory"]
    assert len(original) == 67

    def describe(vals):
        return np.percentile(vals, [0, 16, 50, 84, 100]).tolist() if vals else None

    clean_out = {
        k: sum(r.get(k, 0) for r in measured)
        for k in ("color_outlier_count", "outliers_with_neighbor_within_seeing")
    }
    summary = dict(
        qualified_records=len(rec),
        seeds=len(all_seeds),
        current_seed_states=dict(Counter(r["final_state"] for r in all_seeds)),
        records_fully_disposed=len(rec) - len(open_records),
        records_without_final_evidence=len(open_records),
        registered_missing=len(inv),
        missing_seed_fields=len({r["field"] for r in inv if r["state"] == "pending"}),
        original_modes=sum(r["origin"] != "new" for r in ledger),
        original_mode_states=dict(Counter(r["outcome"] for r in ledger if r["origin"] != "new")),
        all_mode_states=dict(Counter(r["outcome"] for r in ledger)),
        branch_states=dict(Counter(r["state"] for r in outcomes.values())),
        grades=[dict(batch=b, assessment=a, rows=n) for (b, a), n in old.items()],
        original_positions=195,
        retained=115,
        original_science_states=dict(Counter(r["science_state"] for r in rows if r["batch"] != "inventory")),
        master_rows=len(rows),
        new_ungraded=len(rows) - 195,
        new_mode_associations=len(ass),
        newly_supported=sum(
            r["science_state"] == "locally_supported" and r["batch"] == "inventory" for r in rows
        ),
        expanded_objects=len(measured),
        independent_new_confirmations=0,
        profile_summary={
            k: describe([r[k] if k != "conditional_MV" else r[k][1] for r in original])
            for k in ("distance_kpc", "radius_pc", "conditional_MV")
        },
        first_set_size_below_15=sum(r["radius_pc"] < 15 for r in original),
        initial_boundaries=sum(
            read(OUT / "evidence" / (r["number"] + ".json"))["original_boundary"] for r in original
        ),
        remaining_profile_faces=dict(
            Counter(k for r in original if r["boundary_test"] for k in r["boundary_test"]["remaining_faces"])
        ),
        remaining_boundary_objects=sum(
            bool(r["boundary_test"] and r["boundary_test"]["remaining_faces"]) for r in original
        ),
        in_refined_domain=sum(r["in_refined_domain"] for r in original),
        **clean_out,
    )

    def rho(values):
        if len(set(values)) < 2:
            return None
        return float(spearmanr([r["radius_pc"] for r in original], values).statistic)

    summary["radius_seeing_spearman"] = rho([max(r["seeing_gr"]) for r in original])
    gr_residuals = [r["residual_gr_band_count"] for r in original]
    summary["radius_gr_residual_count_spearman"] = rho(gr_residuals)
    summary["original_residual_count_range"] = [min(gr_residuals), max(gr_residuals)]
    summary["new_seed_mode_outcomes"] = [
        dict(numeric=r["outcome"], local_state=r.get("branch_status"))
        for r in ledger
        if r["origin"] == "new" and r.get("branch_status")
    ]
    summary["cohort_joint_background_groups"] = {
        b: dict(Counter(r["science_state"] for r in rows if r["batch"] == b))
        for b in ("main", "addition", "N", "inventory")
    }
    summary["review_change_total"] = sum(
        r["followup_priority"] in ("new_evidence_review", "reconsider_changed_evidence") for r in rows
    )
    summary["detailed_modes_total"] = len(list((OUT / "evidence").glob("*.json")))
    summary["matched_environment_65"] = read(OUT / "host_fixed_sample.json")["ts_by_position"]
    summary["all_profiled_object_quantiles"] = {
        name: {
            key: describe([r[key][1] if key == "conditional_MV" else r[key] for r in cohort])
            for key in ("distance_kpc", "radius_pc", "conditional_MV")
        }
        for name, cohort in (
            ("all", measured),
            ("ungraded", [r for r in measured if r["batch"] == "inventory"]),
        )
    }
    summary["profiled_new_in_domain"] = sum(
        r["in_refined_domain"] for r in measured if r["batch"] == "inventory"
    )
    summary["new_mode_boundary_limited"] = sum(
        bool(e["measured"].get("extension") and e["measured"]["extension"]["remaining_faces"])
        for p in (OUT / "evidence").glob("*.json")
        if (e := read(p))["number"] in branch_by
    )
    summary["new_object_states"] = dict(
        Counter(r["science_state"] for r in rows if r["batch"] == "inventory")
    )
    summary["reconsider_prior_negative"] = sum(
        r["followup_priority"] == "reconsider_changed_evidence" for r in rows
    )
    summary["new_tested_modes_by_physical_object"] = len({a["object"] for a in ass})
    summary["prior_three_comparisons"] = len(comparisons)
    summary["records_with_any_fit_now"] = sum(
        int(r["fits"]) > 0 or r["detection"] in added_records for r in rec
    )
    summary["mode_rows_total"] = len(ledger)
    summary["unique_production_units"] = len({r["unit"] for r in rec})
    summary["imaging_priority_within_15pc"] = sum(
        r["radius_pc"] < 15 for r in original if r["followup_priority"] == "deep_imaging_priority"
    )
    prior_ten = [read(OUT / "evidence" / (n + ".json")) for n in short]
    summary["prior_imaging_best_radius_lt15_before"] = sum(
        float(short[n]["rh_pc"]) < 15 for n in short if short[n]["priority"] == "deep_imaging_priority"
    )
    summary["template_comparisons"] = [
        dict(
            arm=z["age"] + "Gyr-Z0." + z["Z"],
            delta_DM=z["best"][0]["dm"] - e["measured"]["best"][0]["dm"],
            ratio_rh=z["rh_pc"] / e["measured"]["rh_pc"],
            delta_MV=(z["MV"][1] - e["measured"]["lum"]["MV"][1]) if z["MV"] else None,
        )
        for e in prior_ten
        for z in e["templates"]
    ]
    summary["prior_ten_passbands"] = {
        b: dict(
            measured=sum(e["colour_counts"][b]["measured"] for e in prior_ten),
            outliers=sum(z["band"] == b for e in prior_ten for z in e["colour_outliers"]),
            no_validated_native_template=sum(
                e["colour_counts"][b]["no_validated_native_template"] for e in prior_ten
            ),
            neighbor_within_seeing=sum(
                z["band"] == b and z["neighbor_within_seeing"]
                for e in prior_ten
                for z in e["colour_outliers"]
            ),
        )
        for b in "iz"
    }
    summary["old_45_grid_negative_control"] = {k: read(V1 / "pilot/N140.json")[k] for k in ("k", "N")}
    summary["historical_hashless_numeric_pass"] = sum(
        "missing_members" in r.get("failures", "").split("|")
        and not (
            set(r["failures"].split("|"))
            - {"missing_members", "missing_image", "A_size_or_DM", "distance_shift"}
        )
        for r in ledger
    )
    summary["eligible_unclosed"] = {
        k: v
        for k, v in Counter(r.get("branch_status", r["outcome"]) for r in ledger).items()
        if k
        in (
            "missing_verified_membership",
            "pending_measurement",
            "pending_native_image",
            "pending_input_or_measurement",
            "unassessable_native_center",
        )
    }
    summary["old_ten_boundaries"] = {
        k: sum(
            bool(r.get("boundary_test")) and (k == "extended" or bool(r["boundary_test"]["remaining_faces"]))
            for r in original
            if r["number"] in short
        )
        for k in ("extended", "still_limited")
    }
    for k in ("turnoff_gr", "target_limits_gr", "expected_selected_now", "expected_resolved_to_target"):
        assert all(k in r for r in rows if r.get("assessment") == "1"), k
    summary["graded_retains_with_observing_predictions"] = sum(
        "turnoff_gr" in r and r.get("assessment") == "1" for r in rows
    )
    summary["same_sky_original_fallback"] = read(V1 / "entry/summary.json")
    write_json(pub / "summary.json", summary)
    write_json(
        dest / "delivery_receipt.json",
        dict(
            master=sha(dest / "science_master.csv"),
            reader=sha(dest / "index.html"),
            mode_index=sha(OUT / "mode_status.csv"),
            seed_index=sha(OUT / "seed_terminal.csv"),
            record_index=sha(OUT / "record_terminal.csv"),
            input_grades=intake["inputs"],
        ),
    )
    print(
        "master rows",
        len(rows),
        "characterized",
        len(measured),
        "branch states",
        summary["branch_states"],
        flush=True,
    )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", action="store_true")
    args = parser.parse_args()
    main()
    if args.archive:
        from scripts.v16_archive import archive

        archive()
