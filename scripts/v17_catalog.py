"""Seal the existing DR11 catalogue from private archived tables. Run on a shared CPU."""

import argparse
import csv
import hashlib
import json
import shutil
from collections import Counter, defaultdict
from html import escape
from pathlib import Path

from ls_satsearch.run import read_csv, write_csv, write_json, sha
from scripts.v14_post_controls import candidate, clean
from scripts.v14_post_review import compact
from scripts.v16_delivery import reader, table_json
from scripts.v16_validate import Links
from PIL import Image

csv.field_size_limit(32 << 20)
TAG = "dr11-candidate-catalog-v1"
UPSTREAM = "037974998fb2089783e22329e0df6240dc6a9ad6"
ARCHIVE_HASH = "f19b7b8fe27f3d5bb87e77535834bf5397b433059100847b6b8560380e11b39a"
HOME = Path.home() / "projects/legacy-satellite-search/private"
ARCHIVE = (
    Path((HOME / "one_result_20261210/archive_base.txt").read_text().strip())
    / "one_result_20261210"
)
V1 = HOME / "science_v1_20261209"
SOURCE = ARCHIVE / "delivery/private"


def read(path):
    return json.loads(path.read_bytes())


def unique(rows, key):
    index = {r[key]: r for r in rows}
    assert len(index) == len(rows)
    return index


def archive_path(raw):
    path = Path(raw)
    if "one_result_20261210" in path.parts:
        return ARCHIVE.joinpath(
            *path.parts[path.parts.index("one_result_20261210") + 1 :]
        )
    assert "science_v1_20261209" in path.parts
    return V1.joinpath(*path.parts[path.parts.index("science_v1_20261209") + 1 :])


def reconcile_indexes(dest):
    modes = read_csv(ARCHIVE / "mode_status.csv")
    records = read_csv(ARCHIVE / "record_terminal.csv")
    seeds = read_csv(ARCHIVE / "seed_terminal.csv")
    detections = unique(records, "detection")
    assert (len(records), len(seeds), len(modes)) == (10356, 22908, 20595)
    assert {r["detection"] for r in seeds} == detections.keys()
    assert {r["detection"] for r in modes} <= detections.keys()
    branches = unique(
        [m for m in modes if m["outcome"] == "branch_local_test"], "branch"
    )
    coverage = defaultdict(list)
    new = {}
    states = Counter()
    for m in modes:
        state = m["branch_status"] or m["outcome"]
        if m["outcome"] == "branch_local_test":
            assert state in {
                "local_tests_failed",
                "control_or_background_limited",
                "matched_sky_supported",
                "unassessable_native_center",
            }
        else:
            assert state in {
                "historical_numeric_exclusion",
                "exact_existing_binding",
                "archived_alternative",
                "known_central_distance_response",
                "existing_supported_physical_branch",
                "failed_tests",
            }
        m["evidence_state"] = state
        if state == "unassessable_native_center":
            rel = "branches/outcomes/" + m["branch"] + ".json"
            o = read(ARCHIVE / rel)
            checks = o["wcs_recheck"]
            assert o["state"] == state and checks["bricks"] and not checks["valid"]
            for b in checks["bricks"]:
                v = b["values"]
                assert not all(
                    v[x + "_image"] is not None and (v[x + "_invvar"] or 0) > 0
                    for x in "gr"
                )
            coverage[m["detection"]].append(
                dict(
                    branch=m["branch"],
                    receipt=rel,
                    sha256=sha(ARCHIVE / rel),
                    member=m["member_hash"],
                )
            )
            state = "excluded_native_gr_coverage"
        m["catalog_disposition"] = state
        states[state] += 1
        if m["origin"] == "new":
            new[m["branch"]] = state
    assert len(coverage) == 2 and Counter(new.values()) == {
        "failed_tests": 199,
        "local_tests_failed": 1,
        "control_or_background_limited": 1,
    }
    per_record = defaultdict(Counter)
    for s in seeds:
        state = s["final_state"]
        s["historical_stage"] = state
        if state == "passes_pending_image":
            s["final_state"] = new[s["new_mode_key"]]
        assert s["final_state"] in {
            "complete",
            "complete_late",
            "grid_outside_domain",
            *new.values(),
        }
        per_record[s["detection"]][s["final_state"]] += 1
    for r in records:
        d = r["detection"]
        assert (r["entry_complete"] == "False") == (d in coverage)
        r.update(
            evidence_available=r["entry_complete"],
            entry_complete=True,
            catalog_disposition=(
                "excluded_native_gr_coverage" if d in coverage else "disposed"
            ),
            native_support_receipts=table_json(coverage.get(d, [])),
            seed_counts=table_json(per_record[d]),
        )
    for name, rows in (
        ("record_terminal", records),
        ("mode_status", modes),
        ("seed_terminal", seeds),
    ):
        write_csv(dest / (name + ".csv"), rows)
    return branches, states, coverage


def grade_sources(master):
    intake = read(V1 / "delivery/private/intake_receipt.json")
    forms = []
    hashes = {}
    for loc, h in intake["inputs"].items():
        p = Path(loc)
        if p.suffix != ".csv":
            continue
        if not p.exists():
            p = next(f for f in (V1 / p.name, V1 / "inputs" / p.name) if f.is_file())
        assert sha(p) == h
        forms.extend(read_csv(p))
        hashes[p.name] = h
    labels = unique(forms, "number")
    assert {n for n, r in master.items() if r["assessment"]} == labels.keys()
    for n, f in labels.items():
        r = master[n]
        assert (r["assessment"], r["human_notes"], r["human_confidence_archived"]) == (
            f["assessment"],
            f.get("notes", ""),
            f.get("confidence", ""),
        )
    assert Counter(f["assessment"] for f in forms) == {"1": 115, "0": 80}
    assert (
        sum(
            r["science_state"] == "known_positive_control" and r["assessment"] == "1"
            for r in master.values()
        )
        == 2
    )
    return hashes


def reference(n, e, scan_version):
    base = archive_path(e["prior_source"])
    card = read(base / "cards" / (n + ".json"))
    assert card["best"][0]["dm"] == e["colour_pull_dm"]
    assert sha(base / "members" / (n + ".npz")) == card["member_sha"]
    template = card.get("template_sha")
    if not template:
        scan = Path(scan_version["manifest"])
        assert sha(scan) == scan_version["sha"]
        template = read(scan)["model_sha256"]
    return dict(
        dm=e["colour_pull_dm"],
        template_sha256=template,
        member_sha256=card["member_sha"],
        contributors_sha256=sha(base / "images" / (n + ".json")),
        pulls_sha256=sha(base / "colors" / (n + ".csv")),
    )


def assess_modes(dest, ledger):
    mapping = unique(read(ARCHIVE / "physical_branches.json"), "number")
    bindings = unique(read(ARCHIVE / "branch_bindings.json"), "number")
    registry = unique(read_csv(ARCHIVE / "membership_sources.csv"), "branch")
    assert sum(r["legacy_binding"] == "True" for r in registry.values()) == 892
    assert mapping.keys() == {
        n
        for n, m in ledger.items()
        if m["branch_status"]
        in {"matched_sky_supported", "control_or_background_limited"}
    }
    assert len(mapping) == 414 and len({r["object"] for r in mapping.values()}) == 213
    by_object = defaultdict(list)
    for n, assoc in mapping.items():
        b, l = bindings[n], ledger[n]
        o = read(ARCHIVE / "branches/outcomes" / (n + ".json"))
        m = read(ARCHIVE / "branches/measurements" / (n + ".json"))
        mode = b["mode"]
        reg = registry[n]
        assert (
            b["member_hash"]
            == l["member_hash"]
            == reg["sha256"]
            == sha(ARCHIVE / reg["archived"])
        )
        fail = set(filter(None, l["failures"].split("|")))
        assert not fail - {
            "missing_members",
            "missing_image",
            "distance_shift",
            "A_size_or_DM",
        }
        assert compact(
            dict(dm=mode["fit_dm"], rh_arcmin=mode["fit_rh_arcmin"])
        ) and candidate(m)
        im = o["images"]
        assert im["center_supported"] and im["bands"] >= 4 and im["suspect"] < 2
        assert o["state"] == assoc["outcome"] == l["branch_status"]
        sky_ok = o["sky"]["N"] >= 16 and o["sky"]["k"] == 0
        assert sky_ok == (o["state"] == "matched_sky_supported")
        dual_ok = False
        if sky_ok:
            local = read(ARCHIVE / "branches/local" / (n + ".json"))
            dual_ok = (
                all(local["checks"].values())
                and (local["dual_matched_TS"] or 0) >= 4
                and local["bright_cmd_excess"] > 0
                and local["dual_cmd_excess"] > 0
            )
        env_ok = clean(b["environment"])
        causes = []
        if reg["legacy_binding"] == "True":
            assert "missing_members" in fail
            causes.append("recoverable_membership_hash_absent")
        if l["origin"] != "new":
            # v16_modes.plan tested prior exact hash and the prior fallback list
            # before routing this historical mode to branch_local_test.
            causes.append("historical_mode_outside_prior_binding_and_fallback")
        by_object[assoc["object"]].append(
            dict(
                branch=n,
                qualifies=sky_ok and dual_ok and env_ok,
                environment_ok=env_ok,
                dual_checks_pass=dual_ok,
                local_state=o["state"],
                causes=causes,
                historical_failures=sorted(fail),
                detection=l["detection"],
                origin=l["origin"],
                member_hash=reg["sha256"],
                outcome_sha256=sha(ARCHIVE / "branches/outcomes" / (n + ".json")),
                local_sha256=sha(ARCHIVE / "branches/measurements" / (n + ".json")),
                environment=b["environment"],
            )
        )
    return by_object, bindings


def panel(ids, stats):
    anchors = " · ".join('<a href="#obj-{0}">{0}</a>'.format(escape(n)) for n in ids)
    return f"""<p><b>{TAG}</b> · DR11 正式足迹 26,886.65 deg² · μ = 16.50–20.75</p>
<p>已保留 195 条原判读。剩余 {len(ids)} 个位置，均有同一模式的局部、原生图像、背景与环境证据。
10,354 条发现记录有终态证据，另 2 条因中心缺少共同 gr 支持纳入覆盖排除。
历史模式在成员哈希或早期备选检查中遗漏。各对象的 omission_paths 记录实际路径。</p>
<p>先据图判读核心 CMD、径向聚集和背景，再在固定编号表填写 assessment（1 保留，0 剔除）。</p>
<p><a href="remaining_assessment.csv">下载固定编号判读表</a> · <a href="science_master.csv">完整对象表</a>
 · <button onclick="filterReview(this)">仅显示待审对象</button></p>
<section id="review"><b>全部待审编号</b><p>{anchors}</p></section>
<script>const reviewIDs=new Set({json.dumps(ids)});let only=false;function filterReview(b){{only=!only;
document.querySelectorAll('article').forEach(a=>a.hidden=only&&!reviewIDs.has(a.id.slice(4)));
document.querySelectorAll('#list tr').forEach(r=>{{const a=r.querySelector('a');if(a)r.hidden=only&&!reviewIDs.has(a.hash.slice(5));}});
b.textContent=only?'显示全部对象':'仅显示待审对象';}}</script>
<p>距离和尺寸是双背景下的条件拟合。colour_model_reference 对应额外波段残差的原模型。收回本表后先核对保留对象的 i/z 贡献源、模型与宿主背景。</p>"""


def build(dest, code):
    dest.mkdir(parents=True, exist_ok=True)
    (dest / "figures").mkdir(exist_ok=True)
    assert sha(ARCHIVE / "SHA256SUMS") == ARCHIVE_HASH
    expected = dict(
        (name, digest)
        for digest, name in (
            l.split("  ", 1) for l in (ARCHIVE / "SHA256SUMS").read_text().splitlines()
        )
    )
    for name in (
        "physical_branches.json",
        "branch_bindings.json",
        "delivery/private/science_master.csv",
        "record_terminal.csv",
        "seed_terminal.csv",
        "mode_status.csv",
        "membership_sources.csv",
    ):
        assert sha(ARCHIVE / name) == expected[name]
    master = unique(read_csv(SOURCE / "science_master.csv"), "number")
    hashes = grade_sources(master)
    ledger, states, coverage = reconcile_indexes(dest)
    groups, bindings = assess_modes(dest, ledger)
    old = {
        n
        for n, r in master.items()
        if r["assessment"] == "" and r["followup_priority"] == "new_evidence_review"
    }
    assert len(old) == 48 and groups.keys() <= master.keys()
    scans = {r["sha"]: r for r in read_csv(V1 / "baseline/scan_versions.csv")}
    seed_scores = {
        (r["detection"], float(r["peak_rank"])): r["score"]
        for r in read_csv(ARCHIVE / "seed_terminal.csv")
    }
    refs = {}
    limited_modes = 0
    for path in sorted((ARCHIVE / "evidence").glob("*.json")):
        n = path.stem
        assert sha(path) == expected["evidence/" + path.name]
        e = read(path)
        refs[n] = reference(
            n, e, scans[(bindings[n] if n in bindings else master[n])["scan_hash"]]
        )
        ext = e["measured"].get("extension")
        if n in bindings and ext and ext["remaining_faces"]:
            limited_modes += 1
    assert len(refs) == 218
    baseline = read(V1 / "baseline/manifest.json")
    assert baseline["tag"] == "dr11-a-discovery-v1" and baseline["fields"] == [
        6891,
        6861,
        30,
        174,
    ]
    assert (
        abs(baseline["qualified_union_deg2"] - 26886.647579) < 1e-6
        and abs(baseline["seam_without_cut_deg2"] - 6.189) < 0.001
    )
    assert baseline["field_manifests"] == 7511
    assert Counter(
        r["science_state"] for r in master.values() if not r["assessment"]
    ) == {
        "locally_supported": 48,
        "host_environment_unresolved": 161,
        "control_or_background_limited": 3,
    }
    assert sum(bool(r["profile_dm"]) for r in master.values()) == 152
    assert sum(bool(r["assessment"] and r["profile_dm"]) for r in master.values()) == 67
    ids = []
    reasons = Counter()
    for n, r in master.items():
        alts = groups.get(n, [])
        qualified = [a for a in alts if a["qualifies"]]
        details = json.loads(r["alternate_measurements"])
        by = unique(details, "branch")
        assert by.keys() == {a["branch"] for a in alts}
        for a in alts:
            z = by[a["branch"]]
            z["entry_evidence"] = a
            if a["branch"] in refs:
                z["colour_model_reference"] = refs[a["branch"]]
        r["qualifying_branches"] = [a["branch"] for a in qualified]
        r["alternate_measurements"] = details
        selected = r["primary_characterization_mode"]
        if r["assessment"]:
            r["catalog_disposition"] = "previously_assessed"
        elif qualified:
            ids.append(n)
            a = max(
                qualified,
                key=lambda a: (by[a["branch"]]["sky_N"], a["branch"] == n, a["branch"]),
            )
            selected = a["branch"]
            z = by[selected]
            b = bindings[selected]
            mode = b["mode"]
            m = read(ARCHIVE / "branches/measurements" / (selected + ".json"))
            assert z["characterization"]["primary_characterization_mode"] == selected
            r.update(z["characterization"])
            r.update(
                catalog_disposition="remaining_assessment",
                followup_priority="new_evidence_review",
                science_state="locally_supported",
                unit=b["unit"],
                detections="|".join(b["detections"]),
                scan_hash=b["scan_hash"],
                membership_hash=b["member_hash"],
                A_score=seed_scores[(a["detection"], float(ledger[selected]["rank"]))],
                dm=mode["fit_dm"],
                rh_arcmin=mode["fit_rh_arcmin"],
                ra_deg=mode["fit_ra_deg"],
                dec_deg=mode["fit_dec_deg"],
                C_TS=mode["ts"],
                drop3=m["drop3"],
                neff=m["neff"],
                coverage=m["coverage"],
                dual_N=z["sky_N"],
                dual_k=z["sky_k"],
                environment=b["environment"],
            )
            causes = sorted({c for alt in qualified for c in alt["causes"]})
            assert causes and all(alt["origin"] != "new" for alt in qualified)
            r["next_observation"] = (
                "检验预测距模处的暗主序是否与核心聚集同心，或由局部背景、宿主及混叠解释。"
            )
            r["omission_paths"] = causes
            reasons.update(causes)
        else:
            assert alts
            state = (
                "control_or_background_limited"
                if any(a["environment_ok"] for a in alts)
                else "host_environment_unresolved"
            )
            r.update(
                catalog_disposition=state,
                science_state=state,
                followup_priority=(
                    "improve_local_evidence"
                    if state.startswith("control")
                    else "host_comparison"
                ),
            )
        if selected:
            ref = refs[selected]
            r.update(colour_pull_dm=ref["dm"], colour_model_reference=ref)
            e = read(ARCHIVE / "evidence" / (selected + ".json"))
            root = archive_path(e["source"])
            assert sha(root / "cards" / (selected + ".json")) == e["card_sha"]
            assert (
                sha(root / "members" / (selected + ".npz"))
                == e["measured"]["member_sha"]
            )
            img = root / "cards" / (selected + ".png")
            dst = dest / "figures" / (n + ".png")
            if not dst.exists() or sha(dst) != sha(img):
                shutil.copyfile(img, dst)
            r["figure_sha256"] = sha(dst)
    ids.sort()
    assert limited_modes == 19
    assert set(ids) == {
        k for k, r in master.items() if not r["assessment"] and r["qualifying_branches"]
    }
    assert (
        len(master) == 407
        and len([r for r in master.values() if r["assessment"]]) == 195
    )
    stats = dict(
        release=TAG,
        selection_code_commit=code,
        upstream=UPSTREAM,
        registered_records=10356,
        usable_records=10354,
        coverage_exclusions=len(coverage),
        technical_pending=0,
        seeds=22908,
        modes=sum(states.values()),
        mode_dispositions=dict(states),
        old_assessments=195,
        retained=115,
        rejected=80,
        known_controls=2,
        objects=len(master),
        branch_associations=414,
        physical_associations=213,
        characterized_modes=len(refs),
        new_boundary_limited_modes=limited_modes,
        review_count=len(ids),
        added=len(set(ids) - old),
        removed=len(old - set(ids)),
        omission_counts=dict(reasons),
        object_dispositions=dict(
            Counter(r["catalog_disposition"] for r in master.values())
        ),
    )
    rows = list(master.values())
    write_csv(
        dest / "science_master.csv",
        [
            {
                k: table_json(v) if isinstance(v, (dict, list)) else v
                for k, v in r.items()
            }
            for r in rows
        ],
    )
    write_csv(
        dest / "remaining_assessment.csv",
        [dict(number=n, assessment="", notes="") for n in ids],
    )
    reader(dest, rows, [], release_panel=panel(ids, stats))
    parser = Links()
    parser.feed((dest / "index.html").read_text())
    assert len(parser.ids) == len(set(parser.ids)) and all(
        "obj-" + n in parser.ids for n in master
    )
    assert all(
        t[1:] in parser.ids if t.startswith("#") else (dest / t).is_file()
        for t in parser.targets
    )
    for path in parser.images:
        with Image.open(dest / path) as img:
            img.load()
            assert min(img.size) > 400
    assert all("figures/" + n + ".png" in parser.images for n in ids)
    form_ids = [r["number"] for r in read_csv(dest / "remaining_assessment.csv")]
    assert ids == form_ids and all(not master[n]["assessment"] for n in form_ids)
    assert all(f'href="#obj-{n}"' in panel(ids, stats) for n in ids)
    seal = dict(
        **stats,
        ids=ids,
        prior_review_added=sorted(set(ids) - old),
        prior_review_removed=sorted(old - set(ids)),
        coverage_receipts=coverage,
        label_sources=hashes,
        archive_SHA256SUMS=ARCHIVE_HASH,
        scope="dr11-a-discovery-v1; formal mu 16.50–20.75, 3–30 pc at entry; exclude 6.189 deg² seam",
        mapping="unchanged physical_branches.json; equivalent position, |delta mu| <= 0.5 and shared p>=0.1 members",
        selection="any original distinct numerically admitted mode passing candidate(), native gr, N>=16/k=0 and clean(); blank grade only",
        environment="sga_radius absent or >3; separation > max(5 arcmin, twice known rh)",
        files={
            p.name: sha(p)
            for p in sorted(dest.iterdir())
            if p.suffix in {".csv", ".html"}
        },
        baseline={
            p.name: sha(p) for p in sorted((V1 / "baseline").iterdir()) if p.is_file()
        },
        figures={p: sha(dest / p) for p in parser.images},
    )
    write_json(dest / "manifest.json", seal)
    stats["private_manifest_sha256"] = sha(dest / "manifest.json")
    stats["assessment_ids_sha256"] = hashlib.sha256(
        ("\n".join(ids) + "\n").encode()
    ).hexdigest()
    write_json(dest / "public_summary.json", stats)
    print(json.dumps(stats), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("destination", type=Path)
    parser.add_argument("code_commit")
    args = parser.parse_args()
    build(args.destination, args.code_commit)
