"""Follow fixed-aperture profile boundaries and make falsifiable, native-band predictions."""

import argparse
import ast
import itertools
import tarfile
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from scripts import v15_profiles
from scripts.v15_context import host
from scripts.v15_candidate import OUT as V1, OLD, bindings, read
from scripts.v14_post_photometry import local_data
from scripts.v14_post_review import DATA
from scripts.v16_entry import OUT
from scripts.v16_profiles import queue
from ls_satsearch.run import read_csv, write_json, sha
from ls_satsearch.search import CMD, load_isochrone


def directories(folder):
    for name in ("cards", "grids", "members", "images", "z"):
        (folder / name).mkdir(parents=True, exist_ok=True)
    for name in ("local", "joint", "sdss.dat"):
        if not (folder / name).exists():
            (folder / name).symlink_to(V1 / name)


def grow(original, evaluate, grid, rh, dm, pix, extent, weights, cmd, use):
    grid.extend([{k: (int(v) if k == "bg" else float(v)) for k, v in r.items()} for r in read_csv(original)])
    keys = ("dx", "dy", "rh", "dm")
    seen = {tuple(r[k] for k in keys) for r in grid}
    original_size = len(grid)
    history = []
    bounds = (
        (-1.5 * rh, 1.5 * rh),
        (-1.5 * rh, 1.5 * rh),
        (max(pix / 2, rh / 12), max(3 * rh, extent / 2)),
        (dm - 2.5, dm + 2.5),
    )
    while True:
        axes = [sorted({s[i] for s in seen}) for i in range(4)]
        additions = [set() for _ in axes]
        touch = set()
        for h in range(2):
            opt = max((r for r in grid if r["bg"] == h), key=lambda r: r["ts"])
            for i, k in enumerate(keys):
                for end, sign in ((0, -1), (-1, 1)):
                    edge = axes[i][end]
                    if opt[k] != edge:
                        continue
                    touch.add(k + ("+" if sign > 0 else "-"))
                    step = (rh * 0.5, rh * 0.5, 0, 0.25)[i]
                    value = edge * 1.5**sign if i == 2 else edge + sign * step
                    value = float(np.clip(value, *bounds[i]))
                    if sign * (value - edge) > 1e-8:
                        additions[i].add(value)
        history.append(sorted(touch))
        if not any(additions):
            break
        expanded = [sorted(set(a) | b) for a, b in zip(axes, additions)]
        todo = [p for p in itertools.product(*expanded) if p not in seen]
        evaluate(todo)
        seen.update(todo)
    for v in {r["dm"] for r in grid}:
        if v not in weights:
            weights[v] = cmd.weights(v)[1][use]
    return grid, dict(
        original_rows=original_size,
        grid_rows=len(grid),
        initial_faces=history[0],
        remaining_faces=history[-1],
        limits=bounds,
        history=history,
        limits_definition="fixed seed aperture, centre +/-1.5 seed radii; resolved grid floor, fixed-aperture size ceiling; seed DM +/-2.5",
    )


def prepare_templates():
    model_dir = OUT / "templates"
    model_dir.mkdir(exist_ok=True)
    with tarfile.open(DATA / "resources/ugali-isochrones-tiny.tar.gz") as ar:
        members = {m.name.lstrip("./"): m for m in ar.getmembers()}
        for survey, age, z in itertools.product(("des", "sdss"), ("10", "12"), ("00010", "00020")):
            rel = f"isochrones/{survey}/bressan2012/iso_a{age}.0_z0.{z}.dat"
            dest = model_dir / f"{survey}-{age}-{z}.dat"
            if not dest.exists():
                dest.write_bytes(ar.extractfile(members[rel]).read())


def evidence(row, *, branch=False):
    n = row["number"]
    dest = OUT / "evidence" / (n + ".json")
    if dest.exists():
        return
    local_root = OUT / "branches" if branch else V1
    measure_root = OUT / "branches" if branch else OLD
    v15_profiles.OLD = measure_root
    base = (
        OUT / "branch-profiles"
        if branch
        else (V1 if (V1 / "cards" / (n + ".json")).exists() else OUT / "profiles")
    )
    first = read(base / "cards" / (n + ".json"))
    assert sha(base / "members" / (n + ".npz")) == first["member_sha"]
    loc = read(local_root / "local" / (n + ".json"))
    m = read(measure_root / "measurements" / (n + ".json"))
    current = base
    if first["boundary"]:
        current = OUT / ("branch-extension" if branch else "extension")
        v15_profiles.OUT = current
        v15_profiles.profiles(row, extend=partial(grow, base / "grids" / (n + ".csv")))
    card = read(current / "cards" / (n + ".json"))
    assert sha(current / "members" / (n + ".npz")) == card["member_sha"]
    best = card["best"][0]
    f, area, raw, s, _, _, model, cfg, ids = local_data(row, max(36, 12 * m["rh"]))
    path = DATA / "resources" / cfg["isochrone"]
    hdr = next(l[1:].split() for l in open(path) if "int_IMF" in l and "M_ini" in l)
    stages = np.loadtxt(path, usecols=[hdr.index("stage" if "stage" in hdr else "label")])
    mags, imf, _ = model
    ms = np.flatnonzero((stages < 2) & (stages >= 0))
    turn = ms[np.argmin((mags[:, 0] - mags[:, 1])[ms])]
    mt = mags[turn] + best["dm"]
    # Exposure goal: reach one magnitude below the turnoff and the formal faint cuts.
    limits = np.array([cfg["g_max"], cfg["r_max"]])
    deeper = np.maximum(mt + 1.0, limits + 1.0)
    predicted = mags + best["dm"]
    bright = np.array(card["lum"]["bright_limits"])
    norm = imf[(predicted <= bright).all(1)].sum()

    def count(lim):
        return float(card["lum"]["bright_expected_members"] * imf[(predicted <= lim).all(1)].sum() / norm)

    x, y = f.xy(card["ra"], card["dec"])
    rad = np.hypot(s[:, 0] - x, s[:, 1] - y)
    pix = 2 * f.limit / len(area)
    axis = (np.arange(len(area)) + 0.5) * pix - f.limit
    ri = best["rh"]
    ix = np.flatnonzero(abs(axis - x) <= 6 * ri + pix)
    iy = np.flatnonzero(abs(axis - y) <= 6 * ri + pix)
    a, b = np.meshgrid(axis[ix] - x, axis[iy] - y)
    ar = np.hypot(a, b)[area[np.ix_(iy, ix)]]
    a_on = (ar <= 1.5 * ri).sum()
    a_off = ((ar > 3.5 * ri) & (ar <= 6 * ri)).sum()
    locus = CMD.top_hat(s[:, 2:4], s[:, 4:6], best["dm"], model[2])
    luminous = (s[:, 2:4] <= limits - 0.5).all(1)
    split = {}
    for k, mask in (("bright", luminous), ("faint", ~luminous)):
        on = int((locus & mask & (rad <= 1.5 * ri)).sum())
        off = int((locus & mask & (rad > 3.5 * ri) & (rad <= 6 * ri)).sum())
        split[k] = dict(
            on=on,
            off=off,
            area_ratio=float(a_on / a_off) if a_off else None,
            excess=float(on - off * a_on / a_off) if a_off else None,
        )
    # Diagnose old colour pulls against the exact contributing star and the original fitted DM.
    originals = read(base / "images" / (n + ".json"))["sources"]
    stars = {tuple(v["id"]): v for v in originals}
    gx, gy = f.xy(raw["RA"], raw["DEC"])
    tree = cKDTree(np.column_stack((gx, gy)))
    lookup = {tuple(int(v[k]) for k in ("RELEASE", "BRICKID", "OBJID")): i for i, v in enumerate(raw)}
    flags = []
    pulls = read_csv(base / "colors" / (n + ".csv"))
    for c in pulls:
        if c["state"] != "measured" or abs(float(c["pull"])) <= 3:
            continue
        key = tuple(ast.literal_eval(c["id"]))
        v = stars[key]
        j = lookup[key]
        neighbor = float(tree.query([gx[j], gy[j]], k=2)[0][1] * 60)
        flags.append(
            dict(
                id=key,
                band=c["band"],
                pull=float(c["pull"]),
                gr_image=v,
                neighbor_arcsec=neighbor,
                neighbor_within_seeing=neighbor <= max(loc["seeing"]),
            )
        )
    comparisons = []
    # Restrict template tests to the preidentified DM-degenerate South examples.
    if n in ("22", "S06", "65") and cfg.get("region", "south") == "south":
        for age, z in (("10", "00010"), ("12", "00020")):
            folder = OUT / f"alternative-{age}-{z}"
            v15_profiles.OUT = folder
            pair = [OUT / "templates" / f"{sv}-{age}-{z}.dat" for sv in ("des", "sdss")]
            v15_profiles.profiles(row, template_pair=pair)
            cc = read(folder / "cards" / (n + ".json"))
            comparisons.append(
                dict(
                    age=age,
                    Z=z,
                    best=cc["best"],
                    D=cc["distance_kpc"],
                    rh_pc=cc["rh_pc"],
                    MV=cc["lum"].get("MV"),
                    profile=cc["profile"],
                    source_sha=sha(pair[0]),
                )
            )
    host_results = None
    if n == "65":
        known = next(r for r in read_csv(V1 / "delivery/private/science_master.csv") if r["number"] == n)
        host_results = [
            host(row, known, fixed_dm=float(known["known_dm"])),
            read_csv(V1 / "host_models_v2.csv")[0],
        ]
    write_json(
        dest,
        dict(
            number=n,
            source=str(current),
            prior_source=str(base),
            card_sha=sha(current / "cards" / (n + ".json")),
            measured=card,
            original_boundary=first["boundary"],
            colour_pull_dm=first["best"][0]["dm"],
            colour_outliers=flags,
            colour_counts={
                b: {
                    st: sum(c["state"] == st and c["band"] == b for c in pulls)
                    for st in ("measured", "missing_native_weight", "no_validated_native_template")
                }
                for b in "iz"
            },
            split_cmd=split,
            templates=comparisons,
            template_scope="native archive models only; unresolved population degeneracy otherwise",
            host=host_results,
            turnoff_gr=mt.tolist(),
            target_limits_gr=deeper.tolist(),
            expected_selected_now=count(limits),
            expected_resolved_to_target=count(deeper),
            prediction_definition="ideal native gr stars in fitted aperture; normalized by model-weighted bright membership, before new classification losses",
            target_seeing_arcsec=min(
                1.0, 0.7 * min(loc["seeing"]), max(0.25, 0.5 * card["nearest_arcsec_min"])
            ),
            seeing_current=loc["seeing"],
            depth_current=loc["g_r_5sigma"],
            bright_member_retention=loc["expected_bright_fraction"],
        ),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--workers", type=int, default=2)
    p.add_argument("--existing-only", action="store_true")
    args = p.parse_args()
    (OUT / "evidence").mkdir(exist_ok=True)
    for folder in ("extension", "alternative-10-00010", "alternative-12-00020"):
        directories(OUT / folder)
    prepare_templates()
    rows = bindings()
    nums = [n for n in queue() if not args.existing_only or (V1 / "cards" / (n + ".json")).exists()]
    with ProcessPoolExecutor(args.workers) as pool:
        list(pool.map(evidence, [rows[n] for n in nums]))
