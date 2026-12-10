"""Reuse a field's catalogue index within a worker, preserving the exact frozen crop and row order."""

from functools import lru_cache
import os
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from scripts.v14_post_review import DATA, read
from ls_satsearch.run import field_cache, sha
from ls_satsearch.search import load_isochrone
from ls_satsearch.data import select


@lru_cache(maxsize=1)
def indexed(scanpath):
    scan = read(scanpath)
    cfg = dict(scan["config"])
    cfg.setdefault("region", "south")
    f, raw, area, _ = field_cache(
        Path(os.environ["LS_DR11_ROOT"]), DATA, scan["field"], cfg, None, cache_only=True
    )
    mod = DATA / "resources" / cfg["isochrone"]
    assert sha(mod) == scan["model_sha256"]
    x, y = f.xy(raw["RA"], raw["DEC"])
    xy = np.column_stack([x, y])
    return f, raw, area, cfg, load_isochrone(mod), xy, cKDTree(xy)


def crop(row, half):
    f, full, area, cfg, model, xy, tree = indexed(row["scan"])
    mode = row["mode"]
    centre = np.array(f.xy(float(mode["fit_ra_deg"]), float(mode["fit_dec_deg"])))
    ix = np.asarray(tree.query_ball_point(centre, half, p=np.inf), dtype=int)
    ix.sort()
    ix = ix[np.all(abs(xy[ix] - centre) < half, axis=1)]
    raw = full[ix]
    sample, _, valid, mags, ok = select(raw, f, area, cfg)
    return f, area, raw, sample, valid, mags, model, cfg, raw[["RELEASE", "BRICKID", "OBJID"]][ok]
