"""Conditional local C likelihood grids for the retained sample and diagnostic controls."""

from concurrent.futures import ProcessPoolExecutor
import numpy as np
from ls_satsearch.run import write_json
from ls_satsearch.search import CMD, point_fit
from scripts.v14_post_photometry import local_data, DIAGNOSTIC_NUMBERS
from scripts.v14_post_review import OUT, read


def profile(r):
    num = r["number"]
    path = OUT / "profiles" / (num + ".json")
    if path.exists():
        return
    m = r["mode"]
    rh, mu = [float(m[k]) for k in ("fit_rh_arcmin", "fit_dm")]
    f, area, raw, s, valid, mags, model, cfg, ids = local_data(r, max(18.0, 9 * rh) + 0.5)
    x, y = f.xy(float(m["fit_ra_deg"]), float(m["fit_dec_deg"]))
    cmd = CMD(s, model, cfg)
    data = []
    for dm in (mu - 0.25, mu, mu + 0.25):
        _, ratio = cmd.weights(dm)
        for radius in (0.7 * rh, rh, 1.4 * rh):
            for dx, dy in ((0, 0), (0.35, 0), (-0.35, 0), (0, 0.35), (0, -0.35)):
                peak = dict(x=x + dx * rh, y=y + dy * rh, dm=dm, rh_arcmin=radius)
                fit, _, _ = point_fit(s, None, f, area, peak, ratio=ratio)
                if fit:
                    data.append(
                        dict(
                            dm=dm,
                            rh=radius,
                            dx=dx * rh,
                            dy=dy * rh,
                            ts=fit["ts"],
                            richness=fit["richness"],
                        )
                    )
    write_json(
        path,
        dict(
            number=num,
            grid=data,
            scope="common local CMD background; relative-likelihood grid, no posterior",
        ),
    )


if __name__ == "__main__":
    (OUT / "profiles").mkdir(exist_ok=True)
    rows = [
        r
        for r in read(OUT / "bindings.private.json")
        if r["assessment"] == "1" or r["control"] or r["number"] in DIAGNOSTIC_NUMBERS
    ]
    with ProcessPoolExecutor(3) as pool:
        for _ in pool.map(profile, rows):
            pass
