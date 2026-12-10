"""Apply the frozen entry tests, restore unbound memberships and compare distinct physical branches."""

import argparse
import hashlib
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from collections import defaultdict, Counter
import numpy as np
from scripts.v16_entry import OUT, V1, DATA
from scripts.v16_cache import crop
from scripts.v15_candidate import OLD, read, bindings
from scripts.v14_post_review import QUAL, ROOT, source_rows, separation, compact
from scripts.v14_review_integrity import verify
from scripts.v14_post_photometry import measure, local_data
from ls_satsearch.search import CMD, point_fit
from scripts.v14_post_controls import candidate, matches
from scripts.v14_post_images import measure as inspect_image, ROOT as DR11, stamp
from ls_satsearch.data import load_bricks
from scripts.v14_post_environment import annotate
from ls_satsearch.run import read_csv, write_csv, write_json, sha


def parents():
    return {r["detection_id"]: r for r in read_csv(QUAL)}


@lru_cache(maxsize=8192)
def stars(path):
    with np.load(path) as a:
        return {tuple(x) for x in a["source_ids"][a["probability"] >= 0.1]}


def equivalent(a, b):
    x, y = a["mode"], b["mode"]
    d = separation(*[float(z[k]) for z in (x, y) for k in ("fit_ra_deg", "fit_dec_deg")])
    if (
        d > max(2, min(float(z["fit_rh_arcmin"]) for z in (x, y)))
        or abs(float(x["fit_dm"]) - float(y["fit_dm"])) > 0.5
    ):
        return False
    first, second = stars(a["member"]), stars(b["member"])
    return len(first & second) >= 0.5 * max(1, min(len(first), len(second)))


def restore_group(group):
    first = group[0]
    f, area, _, sample, _, _, model, cfg, ids = local_data(
        dict(scan=first["scan"], mode=first["mode"]), float("inf")
    )
    cmd = CMD(sample, model, cfg)
    weights = lru_cache(maxsize=8)(cmd.weights)
    for r in group:
        mode = r["mode"]
        x, y = f.xy(float(mode["fit_ra_deg"]), float(mode["fit_dec_deg"]))
        peak = dict(x=x, y=y, dm=float(mode["fit_dm"]), rh_arcmin=float(mode["fit_rh_arcmin"]))
        opt, idx, p = point_fit(sample, cmd, f, area, peak, ratio=weights(peak["dm"])[1])
        rec = dict(
            number=r["number"], scan=r["scan"], record=r["context"], state="not_numerically_equivalent"
        )
        if opt:
            rec.update(reconstructed_ts=opt["ts"], recorded_ts=float(mode["ts"]))
            try:
                verify(mode, ids[idx], p)
            except ValueError as err:
                rec["reason"] = str(err)
            else:
                path = OUT / "restored" / (r["number"] + ".npz")
                np.savez_compressed(path, source_ids=ids[idx], probability=p)
                rec.update(state="verified_at_saved_parameters", member=str(path), sha=sha(path))
        write_json(OUT / "restored" / (r["number"] + ".json"), rec)


def existing(row, mc):
    path, line = mc["record_id"].rsplit(":", 1)
    fit = source_rows(path)[int(line) - 1]
    assert fit["field"] == mc["field"] and fit["candidate_group_id"] == mc["group_id"]
    number = "B" + hashlib.sha256(mc["record_id"].encode()).hexdigest()[:12]
    if mc["membership_sha256"]:
        member = DATA / mc["membership_data_path"]
        if not member.is_file() or sha(member) != mc["membership_sha256"]:
            return None
    else:
        folder = fit["field"] + "-" + fit["depth"]
        name = f"membership-{fit['branch']}-{fit['method']}-{fit['rank']}.npz"
        found = {}
        for file in (DATA / "runs").glob("*/" + folder + "/" + name):
            with np.load(file) as a:
                try:
                    verify(fit, a["source_ids"], a["probability"])
                except ValueError:
                    continue
            found[sha(file)] = file
        if len(found) == 1:
            member = next(iter(found.values()))
        else:
            receipt = OUT / "restored" / (number + ".json")
            if receipt.exists() and read(receipt)["state"] == "verified_at_saved_parameters":
                restored = read(receipt)
                member = Path(restored["member"])
                assert sha(member) == restored["sha"]
            else:
                return dict(number=number, mode=fit, member=None, context=mc["record_id"])
    return dict(number=number, mode=fit, member=str(member), member_hash=sha(member), context=mc["record_id"])


def plan():
    prior = list(bindings().values())
    det = parents()
    scans = {
        (k, r["field"]): r
        for r in read_csv(V1 / "baseline/scan_versions.csv")
        for k in r["sources"].split("|")
    }
    records = read_csv(OLD / "mode_audit.private.csv")
    lookup = {}
    for m in read_csv(ROOT / "catalogue/candidate_modes.csv"):
        if m["source_kind"] == "C_followup" and m["fit_status"] == "complete" and m["detection_id"] in det:
            path, line = m["record_id"].rsplit(":", 1)
            raw = source_rows(path)[int(line) - 1]
            lookup[m["detection_id"], float(raw["rank"]), m["membership_sha256"]] = m
    ledger = []
    missing = []
    branches = []
    env = []
    prior_hash = {r["member_hash"]: r for r in prior}
    alts = {r["hash"]: r for r in read_csv(V1 / "entry/fallback.csv")}
    for m in records:
        row = dict(m)
        ledger.append(row)
        failures = set(filter(None, m["failures"].split("|")))
        if failures - {"missing_members", "missing_image", "distance_shift", "A_size_or_DM"}:
            row["outcome"] = "historical_numeric_exclusion"
            continue
        r = prior_hash.get(m["member_hash"])
        if r:
            row.update(outcome="exact_existing_binding", alias=r["number"])
            continue
        if m["member_hash"] in alts:
            alt = alts[m["member_hash"]]
            row.update(
                outcome="archived_alternative",
                alias=alt["representative"],
                alternative=alt["alternative"],
                local_pass=alt["local_pass"],
                image_pass=alt["image_pass"],
            )
            continue
        mc = lookup.get((m["detection"], float(m["rank"]), m["member_hash"]))
        r = existing(row, mc) if mc else None
        if not r:
            row["outcome"] = "missing_verified_membership"
            continue
        if r["member"] is None:
            d = det[m["detection"]]
            sc = scans[d["input"], d["field"]]
            r["scan"] = sc["manifest"]
            row.update(outcome="missing_verified_membership", branch=r["number"])
            if not (OUT / "restored" / (r["number"] + ".json")).exists():
                missing.append(r)
            continue
        row.update(branch=r["number"], member_hash=r["member_hash"])
        branches.append((row, r))
    new = {r["key"]: r for r in read_csv(OUT / "inventory.csv")}
    for file in sorted((OUT / "fits").glob("*.json")):
        fit = read(file)
        if fit["numeric"] != "passes_pending_image":
            continue
        k = new[fit["key"]]
        row = dict(
            detection=k["detection"],
            unit=k["unit"],
            rank=k["peak_rank"],
            origin="new",
            branch=k["key"],
            member_hash=fit["member_hash"],
        )
        ledger.append(row)
        branches.append(
            (
                row,
                dict(
                    number=k["key"],
                    mode=fit["mode"],
                    member=fit["member"],
                    member_hash=fit["member_hash"],
                    context=k["key"],
                ),
            )
        )
    for row, r in branches:
        d = det[row["detection"]]
        scan = scans[d["input"], d["field"]]
        r.update(
            scan=scan["manifest"],
            scan_hash=scan["sha"],
            unit=row["unit"],
            detections=[row["detection"]],
            assessment="",
            control=None,
            batch="inventory",
        )
        v = r["mode"]
        env.append(
            dict(
                key=r["number"],
                ra=float(v["fit_ra_deg"]),
                dec=float(v["fit_dec_deg"]),
                dm=float(v["fit_dm"]),
                region=read(r["scan"])["config"].get("region", "south"),
            )
        )
    annotate(env)
    # Preserve submodes individually; equivalent links always refer directly to a representative.
    index = defaultdict(list)
    for r in prior:
        index[r["unit"]].append(r)
    historical = {
        r["number"]: r for f in ("private_master.csv", "new_screen_summary.csv") for r in read_csv(OLD / f)
    }
    chosen = []
    for (row, r), e in zip(branches, env):
        r["environment"] = e
        row.update(environment=e["nearest"], sep=e["separation"], sga_radius=e.get("sga_radius"))
        # Bound the central response to catalogued systems in both space and population distance.
        if (
            e["known_dm"]
            and e["known_rh"]
            and e["separation"] <= 2 * float(e["known_rh"])
            and abs(e["dm"] - float(e["known_dm"])) <= 0.5
        ):
            row["outcome"] = "known_central_distance_response"
            continue
        same = next((x for x in index[r["unit"]] if equivalent(r, x)), None)
        if same:
            row["physical_alias"] = same["number"]
            hist = historical.get(same["number"], {})
            if hist.get("disposition") in (
                "photometric_follow_up",
                "locally_supported_pending_controls",
                "known_positive_control",
            ):
                row.update(outcome="existing_supported_physical_branch", alias=same["number"])
                continue
        row["outcome"] = "branch_local_test"
        chosen.append(r)
        index[r["unit"]].append(r)
    write_json(OUT / "restore_queue.json", missing)
    write_csv(OUT / "mode_ledger.csv", ledger)
    write_json(OUT / "branch_bindings.json", chosen)
    print("ledger", len(ledger), dict(Counter(r["outcome"] for r in ledger)), flush=True)


@lru_cache(maxsize=2)
def bricks(region):
    return load_bricks(DR11, region)


def center_supported(r):
    reg = read(r["scan"])["config"].get("region", "south")
    b = bricks(reg)
    ra, dec = [float(r["mode"][k]) for k in ("fit_ra_deg", "fit_dec_deg")]
    wraps = b["RA1"] > b["RA2"]
    good = np.where(wraps, (ra >= b["RA1"]) | (ra < b["RA2"]), (ra >= b["RA1"]) & (ra < b["RA2"]))
    for raw in b["BRICKNAME"][good & (dec >= b["DEC1"]) & (dec < b["DEC2"])]:
        name = raw.decode().strip() if isinstance(raw, bytes) else str(raw).strip()
        pre = DR11 / reg / "coadd" / name[:3] / name
        vals = [
            stamp(pre / f"legacysurvey-{name}-{kind}-{band}.fits.fz", ra, dec)
            for band in "gr"
            for kind in ("image", "invvar")
        ]
        if (
            all(v is not None and np.isfinite(v[7, 7]) for v in vals)
            and min(vals[1][7, 7], vals[3][7, 7]) > 0
        ):
            return True
    return False


def inspect(r):
    sub = OUT / "branches"
    n = r["number"]
    dest = sub / "outcomes" / (n + ".json")
    if dest.exists():
        return
    r["batch"] = "inventory"
    measure(r, sub, source=crop)
    m = read(sub / "measurements" / (n + ".json"))
    state = "local_tests_failed"
    images = None
    sky = None
    if candidate(m):
        inspect_image(r, directory=sub)
        im = read(sub / "images" / (n + ".json"))
        bands = [v for star in im["sources"] for b in "gr" if (v := star.get(b))]
        images = dict(
            bands=len(bands),
            suspect=sum(v["fractional_abs_residual"] > 0.5 and v["rms_residual_noise"] > 2 for v in bands),
        )
        images["center_supported"] = center_supported(r)
        if len(bands) < 4 or not images["center_supported"]:
            state = "pending_native_image"
        elif images["suspect"] >= 2:
            state = "native_image_residuals"
        else:
            sky = matches(r, dual=True, source=crop)
            state = (
                "matched_sky_supported"
                if sky["N"] >= 16 and sky["k"] == 0
                else "control_or_background_limited"
            )
    write_json(
        dest,
        dict(
            number=n,
            state=state,
            images=images,
            sky=sky,
            checks_path=str(sub / "measurements" / (n + ".json")),
        ),
    )


def inspect_checked(r):
    try:
        inspect(r)
    except (ValueError, KeyError, OSError, ZeroDivisionError, IndexError) as exc:
        write_json(
            OUT / "branches/outcomes" / (r["number"] + ".json"),
            dict(
                number=r["number"],
                state="pending_input_or_measurement",
                error=type(exc).__name__ + ": " + str(exc),
            ),
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--workers", type=int, default=3)
    p.add_argument("--plan-only", action="store_true")
    p.add_argument("--reuse-plan", action="store_true")
    p.add_argument(
        "--stop-after-local",
        action="store_true",
        help="Skip production of the physical-object table and reader",
    )
    a = p.parse_args()
    for folder in ("measurements", "outcomes", "images"):
        (OUT / "branches" / folder).mkdir(parents=True, exist_ok=True)
    (OUT / "restored").mkdir(exist_ok=True)
    if a.reuse_plan:
        assert (OUT / "mode_ledger.csv").exists() and len(list((OUT / "fits").glob("*.json"))) == 201
    else:
        plan()
    missing = read(OUT / "restore_queue.json")
    if missing and not a.plan_only:
        by = defaultdict(list)
        for r in missing:
            by[r["scan"]].append(r)
        with ProcessPoolExecutor(min(3, a.workers)) as pool:
            list(pool.map(restore_group, by.values()))
        plan()
    if not a.plan_only:
        with ProcessPoolExecutor(a.workers) as pool:
            jobs = sorted(read(OUT / "branch_bindings.json"), key=lambda r: r["scan"])
            list(pool.map(inspect_checked, jobs, chunksize=6))

        if not a.stop_after_local:
            from scripts.v16_follow import main as characterize_objects
            from scripts.v16_delivery import main as deliver

            characterize_objects(a.workers)
            deliver()
