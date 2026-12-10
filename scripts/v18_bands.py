"""Re-evaluate held-out native i/z measurements at the adopted gr solution."""

import argparse
from collections import Counter
import hashlib
from pathlib import Path

import fitsio
import numpy as np
from scipy.special import logsumexp

from ls_satsearch.run import read_csv, sha, write_json
from scripts.v14_post_images import ROOT, bricknames
from scripts.v14_post_review import DATA, read
from scripts.v17_catalog import ARCHIVE, archive_path
from scripts.v18_inference import table
from scripts.v18_objects import LABELS

METADATA = (
    "RELEASE",
    "BRICKID",
    "OBJID",
    "FRACFLUX_G",
    "FRACFLUX_R",
    "FITBITS",
    "NOBS_I",
    "NOBS_Z",
)
COLS = METADATA + tuple(
    f"{key}_{band}" for band in "IZ" for key in ("FLUX", "FLUX_IVAR", "MW_TRANSMISSION")
)


def saved_evidence(r):
    mode = r["primary_characterization_mode"]
    p = ARCHIVE / "evidence" / (mode + ".json")
    if not p.is_file():
        return {"state": "no_archived_comparisons"}
    evidence = read(p)
    folder = archive_path(evidence["prior_source"])
    pulls = folder / "colors" / (mode + ".csv")
    images = folder / "images" / (mode + ".json")
    if not pulls.is_file() or not images.is_file():
        return {"state": "comparison_source_unavailable"}
    rows = read_csv(pulls)
    ref = {tuple(q["id"]): q["p"] for q in read(images)["sources"]}
    out = {}
    import ast

    for b in "iz":
        selected = [q for q in rows if q["band"] == b]
        measured = [q for q in selected if q["state"] == "measured"]
        unique = {tuple(ast.literal_eval(q["id"])) for q in measured}
        weighted = sum(ref.get(t, 0.0) for t in unique)
        flags = [q for q in measured if abs(float(q["pull"])) > 3]
        out[b] = dict(
            states=dict(Counter(q["state"] for q in selected)),
            comparisons=len(measured),
            unique_contributors=len(unique),
            repeat_comparisons=len(measured) - len(unique),
            source_ids=[list(t) for t in sorted(unique)],
            membership_weight=weighted,
            outliers=len(flags),
        )
    return dict(
        state="measured",
        bands=out,
        dm=evidence["colour_pull_dm"],
        pulls_sha256=sha(pulls),
    )


def observed(region, idset):
    for brick in {i[1] for i in idset}:
        name = bricknames(region).get(brick)
        if not name:
            continue
        path = ROOT / region / "tractor" / name[:3] / f"tractor-{name}.fits"
        if not path.is_file():
            continue
        with fitsio.FITS(path) as f:
            t = f[1]
            col = {k.upper(): k for k in t.get_colnames()}
            all_ids = t.read(columns=[col["OBJID"]], upper=True)["OBJID"]
            ix = np.flatnonzero(
                np.isin(all_ids, [i[2] for i in idset if i[1] == brick])
            )
            a = t.read(columns=[col[n] for n in COLS if n in col], upper=True, rows=ix)
        for q in a:
            yield tuple(int(q[k]) for k in ("RELEASE", "BRICKID", "OBJID")), q


def work(row, root):
    n = row["number"]
    old = saved_evidence(row)
    info = root / "objects" / (n + ".json")
    npz = root / "members" / (n + ".npz")
    if not (info.is_file() and npz.is_file()):
        return dict(prior=old, refined_status="no_bound_refined_members")
    inf = read(info)
    opt = inf["conditional_backgrounds"][0]
    dm = opt["dm"][1]
    region = (
        "north" if any("north" in r for r in row["detections"].split("|")) else "south"
    )
    if region == "north":
        return dict(
            prior=old,
            refined_status="no_validated_BASS_native_i_z_model",
            refined_dm=dm,
        )
    name = max(opt["template_masses"], key=opt["template_masses"].get)
    template = ARCHIVE / "templates" / name
    if not template.exists():
        template = DATA / "resources/isochrones/des/bressan2012" / name
    header, model = table(template)
    i = [header.index(k) for k in ("g", "r", "int_IMF")]
    gr = model[:, i[:2]] + dm
    weights = np.maximum(np.gradient(model[:, i[2]]), 0)
    bands = {b: model[:, header.index(b)] for b in "iz" if b in header}
    with np.load(npz, allow_pickle=False) as a:
        ids = [tuple(map(int, v)) for v in a["source_id"]]
        t = np.argsort(-a["probability"])[:30]
        members = {
            ids[j]: (a["gr"][j], float(a["probability"][j]))
            for j in t
            if a["probability"][j] >= 0.05
        }
    result = []
    for key, q in observed(region, members):
        if key not in members:
            continue
        mag, p = members[key]
        # A 0.05 mag optical model floor plus uncertainty near formal gr depth.
        # The retained gr magnitudes are conditional on detection.
        err = np.hypot(0.05, 0.05 * 10 ** (0.4 * np.clip(mag - 21, -5, 3)))
        lp = np.log(np.maximum(weights, 1e-300)) - 0.5 * (((gr - mag) / err) ** 2).sum(
            axis=1
        )
        w = np.exp(lp - logsumexp(lp))
        for b, m in bands.items():
            U = b.upper()
            keys = [f"FLUX_{U}", f"FLUX_IVAR_{U}", f"MW_TRANSMISSION_{U}", f"NOBS_{U}"]
            if not all(k in q.dtype.names for k in keys):
                continue
            flux, iv, trans, nobs = map(float, [q[k] for k in keys])
            if nobs <= 0 or iv <= 0 or trans <= 0 or not np.isfinite(flux + iv + trans):
                continue
            expected = 10 ** (0.4 * (22.5 - m - dm)) * trans
            mean = w @ expected
            sig = np.sqrt(1 / iv + w @ ((expected - mean) ** 2) + (0.05 * mean) ** 2)
            result.append(
                dict(
                    id=key,
                    band=b,
                    probability=p,
                    pull=(flux - mean) / sig,
                    neighbour_flux={
                        k: float(q[k]) if np.isfinite(q[k]) else None
                        for k in ("FRACFLUX_G", "FRACFLUX_R")
                        if k in q.dtype.names
                    },
                )
            )
    summary = {}
    for b in "iz":
        band = [r for r in result if r["band"] == b]
        summary[b] = dict(
            measured=len(band),
            unique_contributors=len({r["id"] for r in band}),
            outliers=sum(abs(r["pull"]) > 3 for r in band),
            p_sum=sum(r["probability"] for r in band),
            missing=len(members) - len(band),
        )
    return dict(
        prior=old,
        refined_status=(
            "conditional_modal_template" if result else "no_measured_native_weight"
        ),
        refined_dm=dm,
        template_sha256=sha(template),
        data=summary,
        individual=result,
    )


def main(root):
    out = root / "bands"
    out.mkdir(exist_ok=True)
    for row in read_csv(LABELS / "science_master.csv"):
        if row["assessment"] != "1":
            continue
        p = out / (row["number"] + ".json")
        if p.exists() and (
            read(p)["refined_status"] != "no_bound_refined_members"
            or not (root / "members" / (row["number"] + ".npz")).is_file()
        ):
            continue
        try:
            b = work(row, root)
        except (OSError, ValueError, KeyError) as e:
            b = dict(refined_status="unavailable", reason=str(e))
        write_json(p, b)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    main(p.parse_args().root)
