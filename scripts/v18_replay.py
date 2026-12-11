"""Advance existing native injection detections through local automatic vetting."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import os
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import yaml

from ls_satsearch.data import select
from ls_satsearch.group_budget import groups, matches
from ls_satsearch.review import convert_peak, fit_at_peak
from ls_satsearch.run import field_cache, read_csv, sha, write_json
from ls_satsearch.search import CMD, load_isochrone, point_fit, scan
from scripts.v14_post_controls import candidate, matches as controls
from scripts.v14_post_photometry import measure
from scripts.v14_post_review import DATA, read
from scripts.v14_post_images import stamp
from scripts import v15_local
from scripts.v14_production_replay import MATCHED, ROOT
from scripts.v14_post_review import compact

os.environ["LS_SAT_IMAGE_VERSION"] = "v14_repeat"
from scripts import v13_image_trials as native

IMAGING = Path(os.environ["LS_DR11_ROOT"])


@lru_cache(maxsize=1)
def context(site):
    reg = read(ROOT / "registration.json")
    cfg = reg["configuration"]
    info, plan, _ = native.context(site)
    spec = next(
        r
        for r in yaml.safe_load(MATCHED.read_text())["fields"]
        if r["id"] == info["background"]
    )
    spec = dict(
        spec,
        width=reg["width_deg"],
        buffer_arcmin=reg["buffer_arcmin"],
        role="injection_control",
    )
    staging = Path(os.environ.get("LS_REPLAY_CACHE", DATA))
    try:
        f, released, area, inputs = field_cache(
            IMAGING, DATA, spec, cfg, None, cache_only=True
        )
    except FileNotFoundError:
        if staging == DATA:
            raise
        f, released, area, inputs = field_cache(IMAGING, staging, spec, cfg, None)
    assert inputs == read(ROOT / (site + ".json"))["real_mask_inputs"]
    center = f.xy(float(info["ra_deg"]), float(info["dec_deg"]))
    sep = plan["splice_radius_arcmin"]
    x, y = f.xy(released["RA"], released["DEC"])
    # Limit memory for the blind local fits while retaining the full control region.
    use = (
        (abs(x - center[0]) <= 125)
        & (abs(y - center[1]) <= 125)
        & (np.hypot(x - center[0], y - center[1]) >= sep)
    )
    outer = released[use]
    model = load_isochrone(native.template_paths(DATA, cfg)[0])
    return f, area, outer, cfg, reg["cutoff"], center, sep, model


def combine(f, outer, inner, center, splice):
    x, y = f.xy(inner["RA"], inner["DEC"])
    inner = inner[np.hypot(x - center[0], y - center[1]) < splice]
    names = [k for k in outer.dtype.names if k in inner.dtype.names]
    return np.concatenate(
        (
            outer[names].astype([(k, outer.dtype[k]) for k in names]),
            inner[names].astype([(k, outer.dtype[k]) for k in names]),
        )
    )


def images(folder, m, raw):
    support = list(folder.glob("coadd/*/*/*-maskbits.fits.fz"))
    receipt = {"available": False, "bands": 0, "suspect": 0, "products": []}
    if len(support) != 1:
        return receipt
    base = Path(str(support[0]).removesuffix("-maskbits.fits.fz"))
    products = [
        Path(str(base) + f"-{kind}-{b}.fits.fz")
        for b in "gr"
        for kind in ("image", "model", "invvar")
    ]
    if not all(p.is_file() for p in products):
        return receipt
    receipt["available"] = True
    receipt["products"] = [dict(name=p.name, sha256=sha(p)) for p in products]
    receipt["center_supported"] = all(
        (a := stamp(p, m["ra"], m["dec"])) is not None and a[7, 7] > 0
        for p in products[2::3]
    )
    for star in m["top"][:3]:
        rel, bid, obj = star["source"]
        ix = np.flatnonzero(
            (raw["RELEASE"] == rel) & (raw["BRICKID"] == bid) & (raw["OBJID"] == obj)
        )
        if len(ix) != 1:
            continue
        ra, dec = (float(raw[k][ix[0]]) for k in ("RA", "DEC"))
        for b, i in zip("gr", (0, 3)):
            a, bg, iv = [stamp(p, ra, dec) for p in products[i : i + 3]]
            if any(v is None for v in (a, bg, iv)):
                continue
            good = iv > 0
            if not good.any():
                continue
            residual = a - bg
            if abs(bg[good]).sum() == 0:
                continue
            receipt["bands"] += 1
            receipt["suspect"] += int(
                abs(residual[good]).sum() > 0.5 * abs(bg[good]).sum()
                and np.sqrt(np.mean((residual[good] ** 2) * iv[good])) > 2
            )
    return receipt


def assess(site, folder, peaks, cat=None):
    f, area, outer, cfg, cut, center, splice, model = context(site)
    if cat is None:
        cat, _ = native.native_table(folder)
    raw = combine(f, outer, cat, center, splice)
    stars, _, keep, mags, ok = select(raw, f, area, cfg)
    ids = raw[["RELEASE", "BRICKID", "OBJID"]][ok]
    cmd = CMD(stars, model, cfg)
    output = []
    source_data = (f, area, raw, stars, keep, mags, model, cfg, ids)

    def source(*args):
        return source_data

    for anchor, modes in groups(peaks):
        if anchor["ranking"] < cut:
            break
        if np.hypot(anchor["x"] - center[0], anchor["y"] - center[1]) > splice:
            continue
        for initial in modes:
            if initial["ranking"] < cut:
                continue
            hit = fit_at_peak(initial, stars, f, area, cmd)
            if hit is None:
                continue
            p, fit, indx, prob, ratio = hit
            use = np.ones(len(stars), dtype=bool)
            use[indx[np.argsort(prob)[-3:]]] = False
            reduced, _, _ = point_fit(stars[use], cmd, f, area, p, ratio=ratio[use])
            fit.update(
                n_local=len(indx),
                effective_members=(
                    float(prob.sum() ** 2 / (prob @ prob)) if prob.any() else 0.0
                ),
                C_refit_TS_without_top3=reduced["ts"] if reduced else 0.0,
            )
            mode = dict(
                fit_ra_deg=p["ra_deg"],
                fit_dec_deg=p["dec_deg"],
                fit_dm=p["dm"],
                fit_rh_arcmin=p["rh_arcmin"],
                **fit,
            )
            rec = dict(
                ra_deg=p["ra_deg"],
                dec_deg=p["dec_deg"],
                dm=p["dm"],
                rh_arcmin=p["rh_arcmin"],
                C_TS=fit["ts"],
                anchor=anchor["raw_peak_id"],
                in_domain=compact(dict(dm=p["dm"], rh_arcmin=p["rh_arcmin"])),
            )
            output.append(rec)
            if not rec["in_domain"]:
                continue
            with TemporaryDirectory() as tmp:
                dest = Path(tmp)
                (dest / "local").mkdir()
                (dest / "measurements").mkdir()
                file = dest / "members.npz"
                np.savez(file, source_ids=ids[indx], probability=prob)
                row = dict(
                    number="mode", mode=mode, member=str(file), batch="injection"
                )
                try:
                    measure(row, dest, source=source)
                    m = read(dest / "measurements/mode.json")
                    rec["common_numerical_pass"] = bool(candidate(m))
                    if os.environ.get("LS_AUDIT_NUMERICAL"):
                        from scripts.v19_gates import numerical
                        rec["criteria"] = numerical(m)
                        assert rec["common_numerical_pass"] == all(rec["criteria"].values())
                    if not rec["common_numerical_pass"]:
                        continue
                    v15_local.OUT = v15_local.OLD = dest
                    v15_local.measure(row, source=source)
                    l = read(dest / "local/mode.json")
                    rec["dual_pass"] = (
                        all(l["checks"].values())
                        and (l["dual_matched_TS"] or 0) >= 4
                        and l["bright_cmd_excess"] > 0
                        and l["dual_cmd_excess"] > 0
                    )
                    if not rec["dual_pass"]:
                        continue
                    rec["image"] = images(folder, m, raw)
                    background = controls(row, dual=True, source=source)
                    rec["sky_N"], rec["sky_k"] = background["N"], background["k"]
                    im = rec["image"]
                    rec["available_automatic_checks_pass"] = (
                        im["available"]
                        and im["center_supported"]
                        and im["bands"] >= 4
                        and im["suspect"] < 2
                        and background["N"] >= 16
                        and background["k"] == 0
                    )
                except (ValueError, OSError, KeyError, ZeroDivisionError) as exc:
                    rec["unavailable"] = f"{type(exc).__name__}: {exc}"
    return output


def replay(args):
    row, out = args
    site, trial = row["site"], int(row["trial"])
    dest = out / f"{site}-{trial:02d}.json"
    if dest.exists():
        return site, trial, "cached"
    folder = DATA / "image-v14_repeat" / site / f"trial{trial:02d}"
    peak_path = (
        DATA
        / "runs/v14/production_replay"
        / site
        / f"trial{trial:02d}/all_main_hypotheses.csv"
    )
    validation = read(
        Path("results/v14/repeat/validation") / f"{site}-trial{trial:02d}.json"
    )
    cat, path = native.native_table(folder)
    assert sha(path) == validation["tractor_sha256"]
    peaks = [
        dict(convert_peak(r), ranking=float(r["ranking"])) for r in read_csv(peak_path)
    ]
    f, _, _, cfg, cut, _, _, _ = context(site)
    modes = assess(site, folder, peaks, cat)
    # Truth enters only after all local modes and their quality decisions are recorded.
    assert sha(folder / "truth.npy") == validation["truth_sha256"]
    truth = read(folder / "truth.json")
    blind = matches(groups(peaks), truth, cut, cfg)
    assert blind["spatial"] == (row["spatial"] == "True")
    from astropy.coordinates import SkyCoord

    target = SkyCoord(truth["ra_deg"], truth["dec_deg"], unit="deg")
    for m in modes:
        m["truth_position_match"] = float(
            target.separation(SkyCoord(m["ra_deg"], m["dec_deg"], unit="deg")).arcmin
        ) <= max(2.0, truth["theta_h_arcmin"])
        m["truth_distance_match"] = (
            abs(m["dm"] - (5 * np.log10(truth["D_kpc"]) + 10)) <= 0.25
        )
    write_json(
        dest,
        dict(
            input=row,
            modes=modes,
            tractor_sha256=sha(path),
            peaks_sha256=sha(peak_path),
            job=os.environ["SLURM_JOB_ID"],
        ),
    )
    return site, trial, len(modes)


def blank(site, out):
    dest = out / f"{site}-blank.json"
    if dest.exists():
        return
    f, area, _, cfg, cut, center, splice, model = context(site)
    # Exact original exterior catalogue and native blank under the same discovery policy.
    reg = read(ROOT / "registration.json")
    info, _, _ = native.context(site)
    spec = next(
        r
        for r in yaml.safe_load(MATCHED.read_text())["fields"]
        if r["id"] == info["background"]
    )
    spec = dict(
        spec,
        width=reg["width_deg"],
        buffer_arcmin=reg["buffer_arcmin"],
        role="injection_control",
    )
    try:
        _, outer, _, _ = field_cache(IMAGING, DATA, spec, cfg, None, cache_only=True)
    except FileNotFoundError:
        _, outer, _, _ = field_cache(
            IMAGING,
            Path(os.environ["LS_REPLAY_CACHE"]),
            spec,
            cfg,
            None,
            cache_only=True,
        )
    folder = DATA / "image-v14_repeat" / site / "blank"
    cat, path = native.native_table(folder)
    x, y = f.xy(outer["RA"], outer["DEC"])
    stars = select(
        combine(
            f,
            outer[np.hypot(x - center[0], y - center[1]) >= splice],
            cat,
            center,
            splice,
        ),
        f,
        area,
        cfg,
    )[0]
    _, found, _, _ = scan(stars, f, area, model, cfg)
    peaks = [
        dict(r, channel="A_base", ranking=r["score"])
        for r in found
        if r["branch"] == "main"
    ]
    modes = assess(site, folder, peaks, cat)
    write_json(
        dest,
        dict(
            site=site,
            blank_native_sha256=sha(path),
            modes=modes,
            qualifying_groups=sum(r["ranking"] >= cut for r, _ in groups(peaks)),
            job=os.environ["SLURM_JOB_ID"],
        ),
    )


def main(out, pilot=False, site=None):
    out.mkdir(parents=True, exist_ok=True)
    rows = read_csv(ROOT / "statistics/accepted_trials.csv")
    assert len(rows) == 144
    if site:
        rows = [r for r in rows if r["site"] == site]
    if pilot:
        rows = [next(r for r in rows if r["spatial"] == s) for s in ("True", "False")]
    with ProcessPoolExecutor(2) as pool:
        for status in pool.map(replay, [(r, out) for r in rows]):
            print(status, flush=True)
    if not pilot:
        for s in {r["site"] for r in rows}:
            blank(s, out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--pilot", action="store_true")
    p.add_argument("--site")
    main(**vars(p.parse_args()))
