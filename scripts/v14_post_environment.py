"""Cross-check retained and alternative centres against SGA ellipses and known systems."""

import os
from collections import defaultdict
from pathlib import Path
import fitsio
import numpy as np
from astropy.coordinates import SkyCoord
from scipy.spatial import cKDTree
from ls_satsearch.run import read_csv, write_csv, write_json
from scripts.v14_post_review import OUT, ROOT, QUAL, DATA, read, verify, fit_row
from scripts.v14_closure_controls import geometry_inputs


def sky(ra, dec):
    return SkyCoord(ra, dec, unit="deg")


def annotate(points):
    known = read_csv(ROOT / "census_comparison/known_recovery_summary.csv")
    known = [
        dict(
            name=r["name"],
            ra=float(r["ra_deg"]),
            dec=float(r["dec_deg"]),
            dm=r["literature_dm"],
            rh=r["theta_h_arcmin"],
        )
        for r in known
    ]
    known.extend(
        dict(
            name=r["name"],
            ra=float(r["ra"]),
            dec=float(r["dec"]),
            dm=r["distance_modulus"],
            rh=r["rhalf"],
        )
        for r in read_csv(Path("references/known_globular_centres.csv"))
    )
    kval = sky([r["ra"] for r in known], [r["dec"] for r in known])
    for reg in ("south", "north"):
        subset = [p for p in points if p["region"] == reg]
        if not subset:
            continue
        p = Path(os.environ["LS_DR11_ROOT"]) / "masking" / f"SGA2025-ellipse-v1.6-dr11-{reg}.kd.fits"
        g = fitsio.read(
            p, ext=1, columns=["ra", "dec", "pa", "ba", "diam", "ref_id", "ref_cat"], lower=True
        )
        g = g[(g["diam"] > 0) & (g["ba"] > 0) & (g["ba"] <= 1) & (g["pa"] >= 0)]
        coord = sky(g["ra"], g["dec"])
        tree = cKDTree(coord.cartesian.xyz.value.T)
        for r in subset:
            s = sky(r["ra"], r["dec"])
            sep = s.separation(kval).arcmin
            i = sep.argmin()
            k = known[i]
            r.update(nearest=k["name"], separation=float(sep[i]), known_dm=k["dm"], known_rh=k["rh"])
            ids = tree.query_ball_point(
                s.cartesian.xyz.value, 2 * np.sin(np.deg2rad(g["diam"].max() * 1.5 / 120))
            )
            if ids:
                a = coord[ids].position_angle(s).rad - np.deg2rad(g["pa"][ids])
                norm = (
                    coord[ids].separation(s).arcmin
                    * np.hypot(np.cos(a), np.sin(a) / g["ba"][ids])
                    / (g["diam"][ids] / 2)
                )
                j = norm.argmin()
                idx = ids[j]
                r.update(
                    sga=str(g["ref_cat"][idx]).strip() + ":" + str(g["ref_id"][idx]),
                    sga_radius=float(norm[j]),
                )


def run():
    det = {r["detection_id"]: r for r in read_csv(QUAL)}
    audit = read_csv(OUT / "mode_audit.private.csv")
    bound = read(OUT / "bindings.private.json")
    shown = {r["unit"] for r in bound}
    points = []
    modes = {}
    for r in bound:
        m = r["mode"]
        points.append(
            dict(
                key=r["number"],
                stage="review_C",
                ra=float(m["fit_ra_deg"]),
                dec=float(m["fit_dec_deg"]),
                dm=float(m["fit_dm"]),
                region=read(r["scan"])["config"].get("region", "south"),
            )
        )
    for item in audit:
        if item["baseline_joint"] != "True" and item["reverse"] != "True":
            continue
        d = item["detection"]
        r = det[d]
        reg = "north" if "north" in r["cohort"] else "south"
        k = item["member_hash"]
        if k not in modes:
            points.append(
                dict(
                    key=k,
                    stage="audit_C",
                    ra=float(item["C_ra"]),
                    dec=float(item["C_dec"]),
                    dm=float(item["dm"]),
                    region=reg,
                )
            )
            modes[k] = item
        if d not in modes:
            points.append(
                dict(
                    key=d,
                    stage="audit_A",
                    ra=float(r["ra_deg"]),
                    dec=float(r["dec_deg"]),
                    dm=float(r["highest_dm"]),
                    region=reg,
                )
            )
            modes[d] = r
    dev = [
        r
        for r in read_csv(ROOT / "discovery/south_outside_census/main/sky_group_candidates.csv")
        if r["role"] == "pilot_dev" and r["representative"] == "True" and r["budget"] == "0.3"
    ]
    dev.sort(key=lambda r: -float(r["ranking"]))
    for r in dev[:5] + dev[-5:]:
        points.append(
            dict(
                key=r["group_id"],
                stage="dev",
                ra=float(r["ra_deg"]),
                dec=float(r["dec_deg"]),
                dm=float(r["dm"]),
                region="south",
                A=float(r["ranking"]),
                rh=float(r["rh_arcmin"]),
                on=r["n_on"],
                off=r["n_off"],
                on_area=r["area_on_arcmin2"],
                off_area=r["area_off_arcmin2"],
            )
        )
    annotate(points)
    write_csv(OUT / "environment.private.csv", points)
    e = {r["key"]: r for r in points}

    def eligible(p):
        return p.get("sga_radius", 999) > 1 and p["separation"] > max(5, 2 * float(p["known_rh"] or 0))

    choices = defaultdict(list)
    for m in audit:
        if m["unit"] in shown or not (m["baseline_joint"] == "True" or m["reverse"] == "True"):
            continue
        if not eligible(e[m["member_hash"]]) or not eligible(e[m["detection"]]):
            continue
        if float(m["drop3"]) < 4:
            continue
        choices[m["unit"]].append(m)
    modes_by_hash = {
        (r["detection_id"], r["membership_sha256"]): r
        for r in read_csv(ROOT / "catalogue/candidate_modes.csv")
        if r["source_kind"] == "C_followup" and r["fit_status"] == "complete"
    }
    scans = {
        (s, r["field"]): r
        for r in geometry_inputs()[0]["records"]
        for s in r.get("qualified_source_tables", [])
    }
    additions = []
    for uid, choices1 in sorted(choices.items()):
        m = max(choices1, key=lambda r: (r["baseline_joint"] == "True", float(r["drop3"])))
        mc = modes_by_hash.get((m["detection"], m["member_hash"]))
        d = det[m["detection"]]
        if not mc or mc["detection_id"] != m["detection"]:
            continue
        scan = scans.get((d["input"], d["field"]))
        if not scan:
            continue
        src = DATA / mc["membership_data_path"]
        verify(src, m["member_hash"])
        additions.append(
            dict(
                number="N%03d" % (len(additions) + 1),
                unit=uid,
                assessment="",
                notes="",
                confidence="",
                batch="screen",
                control=None,
                mode=fit_row(mc),
                detections=[m["detection"]],
                records=[d],
                member=str(src),
                member_hash=m["member_hash"],
                context=mc["record_id"],
                scan=scan["manifest"],
                scan_hash=scan["manifest_sha256"],
                mode_flags=m["failures"],
                alternatives=[],
            )
        )
    write_json(OUT / "screen.private.json", additions)
    print(
        "Centers, dev examples, eligible comparison units:",
        len(points),
        len(dev),
        len(additions),
        flush=True,
    )


if __name__ == "__main__":
    run()
