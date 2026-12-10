"""Forced population comparisons with spectroscopic members; local host-plus-field tests."""

import io, tarfile
from pathlib import Path
import numpy as np
import fitsio
from astropy.io import fits
from scipy.optimize import minimize
from scipy.spatial import cKDTree
from ls_satsearch.search import CMD
from ls_satsearch.run import read_csv, write_csv, write_json, sha
from scripts.v14_post_photometry import local_data
from scripts.v14_post_images import ROOT as DR11
from scripts.v14_post_review import DATA, ROOT
from scripts.v15_candidate import OUT, OLD, read, bindings
from scripts.v15_profiles import plummer


def host(row, target, *, fixed_dm=None):
    m = read(OLD / "measurements" / (row["number"] + ".json"))
    f, area, raw, s, _, _, model, cfg, _ = local_data(row, max(45, 10 * m["rh"] + 1))
    x, y = f.xy(m["ra"], m["dec"])
    rh = m["rh"]
    extent = max(12.0, 10 * rh)
    bounds = np.linspace(-extent, extent, 41)
    if row["number"] == "65":
        ra, dec, pa, ba, maj = 227.242, 67.2221, 50, 0.45, 18.3
    else:
        reg = cfg.get("region", "south")
        sg = fitsio.read(
            DR11 / "masking" / f"SGA2025-ellipse-v1.6-dr11-{reg}.kd.fits",
            ext=1,
            columns=["ref_id", "ra", "dec", "pa", "ba", "diam"],
            lower=True,
        )
        g = sg[sg["ref_id"] == int(float(target["sga"].split(":")[-1]))][0]
        ra, dec, pa, ba, maj = g["ra"], g["dec"], g["pa"], g["ba"], g["diam"] / 2
    hx, hy = f.xy(ra, dec)
    angle = np.deg2rad(pa)

    def er(a, b):
        E = a + x - hx
        N = b + y - hy
        return (
            np.hypot(E * np.sin(angle) + N * np.cos(angle), (E * np.cos(angle) - N * np.sin(angle)) / ba)
            / maj
        )

    pix = 2 * f.limit / len(area)
    axis = (np.arange(len(area)) + 0.5) * pix - f.limit
    ix = np.flatnonzero(abs(axis - x) < extent)
    iy = np.flatnonzero(abs(axis - y) < extent)
    a, b = np.meshgrid(axis[ix] - x, axis[iy] - y)
    ok = area[np.ix_(iy, ix)]
    a = a[ok]
    b = b[ok]
    spatial = plummer(np.hypot(a, b), rh)
    dm = m["dm"] if fixed_dm is None else fixed_dm
    locus = CMD.top_hat(s[:, 2:4], s[:, 4:6], dm, model[2])

    def bins(a, b, weight=None):
        return np.histogram2d(a, b, bins=[bounds, bounds], weights=weight)[0]

    n = bins(s[locus, 0] - x, s[locus, 1] - y)
    A = bins(a, b) * pix**2
    S = bins(a, b, spatial) * pix**2
    gx, gy = np.meshgrid((bounds[:-1] + bounds[1:]) / 2, (bounds[:-1] + bounds[1:]) / 2, indexing="ij")
    u = A > 0
    u &= np.hypot(gx, gy) < extent
    # A fixed elliptical host shape, a positive smooth field gradient and a local clump.
    H = bins(a, b, 1 / (1 + er(a, b) ** 2) ** 2) * pix**2
    H /= max(H[u].sum(), 1e-15)
    S /= max(S[u].sum(), 1e-15)

    def fit(clump):
        def obj(par):
            mu = A[u] * np.exp(par[0] + par[1] * gx[u] / extent + par[2] * gy[u] / extent) + H[u] * np.exp(
                par[3]
            )
            if clump:
                mu += S[u] * np.exp(par[4])
            return float(np.sum(mu - n[u] * np.log(mu)))

        init = [np.log(max(n[u].sum() / A[u].sum(), 0.001)), 0, 0, 1]
        bounds1 = [(-15, 10), (-3, 3), (-3, 3), (-16, 16)]
        if clump:
            init += [2]
            bounds1 += [(-16, 16)]
        fits = []
        for log_host in [0.0, np.log(max(1, n[u].sum() * 0.3))]:
            init[3] = log_host
            fits.append(minimize(obj, init, bounds=bounds1, method="L-BFGS-B"))
        return min(fits, key=lambda z: z.fun)

    null = fit(False)
    alt = fit(True)
    return dict(
        number=row["number"],
        elliptical_radius=float(er(0, 0)),
        host=target["sga"] if row["number"] != "65" else "Ursa Minor",
        stars=int(n[u].sum()),
        valid_area=float(A[u].sum()),
        cmd_dm=dm,
        alternative_minus_null_TS=2 * (null.fun - alt.fun),
        clump_counts=np.exp(alt.x[-1]),
        converged=bool(null.success and alt.success),
        null_field_gradient=null.x[1:3].tolist(),
        null_host_counts=np.exp(null.x[3]),
    )


def pop():
    path = OUT / "parsec7.dat"
    cols = next(l[1:].split() for l in open(path) if l.startswith("# Zini"))
    data = np.loadtxt(path)
    assert np.allclose(data[:, cols.index("logAge")], np.log10(7e9), atol=0.0002) and np.allclose(
        data[:, 0], 0.0024
    )
    native = data[:, [cols.index("gmag"), cols.index("rmag")]]
    phase = data[:, cols.index("label")]
    branches = np.split(native, np.flatnonzero(np.diff(phase)) + 1)
    fine = []
    for seg in branches:
        ll = np.r_[0, np.cumsum(np.linalg.norm(np.diff(seg, axis=0), axis=1))]
        z = np.linspace(0, ll[-1], 1 + int(np.ceil(ll[-1] / 0.015)))
        fine.extend(np.column_stack([np.interp(z, ll, v) for v in seg.T]))
    lit = np.array(fine)
    arc = DATA / "resources/ufcs-cerny-18688283/MemberCatalogs_v1.1.tar.gz"
    rows = []
    scans = read(ROOT / "science_closure_20261209/controls_manifest.json")["inputs"]
    table = read_csv(ROOT / "census_comparison/known_recovery_summary.csv")
    fields = {
        r["name"]: r["field"] for r in read_csv(ROOT / "science_closure_20261209/six_controls_summary.csv")
    }
    with tarfile.open(arc) as tar:
        for name in ("BLISS 1", "Koposov 1"):
            key = name.replace(" ", "_")
            starfile = next(i for i in tar.getnames() if "/" + key + "_Members_" in i)
            with fits.open(io.BytesIO(tar.extractfile(starfile).read())) as hd:
                members = hd[1].data.copy()
            print(name, members.names, flush=True)
            canon = {k.lower(): k for k in members.names}
            ra_col = next(canon[k] for k in ("phot_ra", "ra", "ra_deg", "raj2000", "ra_icrs") if k in canon)
            de_col = next(
                canon[k] for k in ("phot_dec", "dec", "dec_deg", "dej2000", "de_icrs") if k in canon
            )
            t = next(r for r in table if r["name"] == name)
            ra, dec, rh, dm = map(
                float, [t["ra_deg"], t["dec_deg"], t["theta_h_arcmin"], t["literature_dm"]]
            )
            path1 = next(p for p in scans if fields[name] + "-base/manifest.json" in p)
            row = dict(scan=path1, mode=dict(fit_ra_deg=ra, fit_dec_deg=dec))
            f, area, raw, s, _, _, model, cfg, ids = local_data(row, 15)
            x, y = f.xy(ra, dec)
            r = np.hypot(s[:, 0] - x, s[:, 1] - y)
            rx, ry = f.xy(members[ra_col], members[de_col])
            dist, ii = cKDTree(s[:, :2]).query(np.column_stack([rx, ry]))
            bound = dist < 1 / 60
            pix = 2 * f.limit / len(area)
            axis = (np.arange(len(area)) + 0.5) * pix - f.limit
            ix = np.flatnonzero(abs(axis - x) <= 6 * rh)
            iy = np.flatnonzero(abs(axis - y) <= 6 * rh)
            ar = np.hypot(axis[ix][None, :] - x, axis[iy][:, None] - y)[area[np.ix_(iy, ix)]]
            on = 1.5 * rh
            scale = (ar <= on).sum() / ((ar > 3.5 * rh) & (ar <= 6 * rh)).sum()
            for distmod in sorted(set([dm, 17.80 if name == "Koposov 1" else dm])):
                for lab, locus in [("production", model[2]), ("7Gyr_Z0.0024", lit)]:
                    z = CMD.top_hat(s[:, 2:4], s[:, 4:6], distmod, locus)
                    n = int((z & (r <= on)).sum())
                    k = int((z & (r > 3.5 * rh) & (r <= 6 * rh)).sum())
                    rows.append(
                        dict(
                            name=name,
                            dm=distmod,
                            model=lab,
                            rh=rh,
                            on=n,
                            off=k,
                            net=n - k * scale,
                            area_ratio=scale,
                            spectroscopic_rows=len(members),
                            unique_sample_matches=len(set(ii[bound])),
                            cmd_matching_unique_members=len(set(ii[bound][z[ii[bound]]])),
                            complete_sample_unique_matches=len(
                                set(ii[bound & np.asarray(members["inCompleteSample"]).astype(bool)])
                            ),
                            template_sha256=(
                                sha(path) if lab != "production" else read(path1)["model_sha256"]
                            ),
                            archive_sha256=sha(arc),
                        )
                    )
    write_csv(OUT / "population.csv", rows)


if __name__ == "__main__":
    rows = bindings()
    joined = {r["number"]: r for r in read_csv(OUT / "joined.csv")}
    if not (OUT / "host_models_v2.csv").exists():
        h = [host(rows[n], joined[n]) for n in ["65", "70", "110", "112"]]
        write_csv(OUT / "host_models.csv", h)
        write_csv(OUT / "host_models_v2.csv", h)
    if not (OUT / "population.csv").exists():
        pop()
