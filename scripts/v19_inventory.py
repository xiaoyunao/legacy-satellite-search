"""Freeze physical associations using checksummed native contributor identities."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path
import json
import numpy as np
from astropy.coordinates import SkyCoord
from ls_satsearch.run import read_csv, sha, write_json
from scripts.v18_objects import LABELS

PREV = LABELS.parent
MASTER = PREV / "analysis/science_master.csv"
DIGEST = "c4f9dea8e332c1da75ea500eb21655177e6707067c5ca1fad92a8f7ef9849fc1"


def inventory(out):
    assert sha(MASTER) == DIGEST
    allrows = read_csv(MASTER)
    rows = [
        r
        for r in allrows
        if r["assessment"] == "1" and r["science_state"] != "known_positive_control"
    ]
    assert len(rows) == 161
    sets = []
    for r in rows:
        f = PREV / "evidence/members" / (r["number"] + ".npz")
        assert sha(f) == json.loads(r["conditional_inference"])["members_sha256"]
        with np.load(f) as a:
            sets.append(set(map(tuple, a["source_id"][a["probability"] >= 0.2])))
    xy = SkyCoord(
        [float(r["ra_deg"]) for r in rows],
        [float(r["dec_deg"]) for r in rows],
        unit="deg",
    )
    parent = list(range(len(rows)))

    def root(i):
        while parent[i] != i:
            i = parent[i]
        return i

    edges = []
    for i, r in enumerate(rows):
        for j in range(i):
            shared = len(sets[i] & sets[j])
            if shared < 4 or shared < 0.5 * min(len(sets[i]), len(sets[j])):
                continue
            d = xy[i].separation(xy[j]).arcmin
            if d > max(1, float(r["rh_arcmin"]), float(rows[j]["rh_arcmin"])):
                continue
            edges.append([r["number"], rows[j]["number"], shared, float(d)])
            parent[root(i)] = root(j)
    groups = defaultdict(list)
    for i, r in enumerate(rows):
        groups[root(i)].append(r)
    assert len(groups) == 139 and len(edges) == 34
    ordered = sorted(
        (
            sorted(
                g, key=lambda r: (float(r["ra_deg"]), float(r["dec_deg"]), r["number"])
            )
            for g in groups.values()
        ),
        key=lambda g: (float(g[0]["ra_deg"]), float(g[0]["dec_deg"])),
    )
    result = {}
    for i, g in enumerate(ordered, 1):
        assert len({r["statistical_unit"] for r in g}) == 1
        result[f"DR11-C{i:03}"] = dict(
            anchor=g[0]["number"],
            ra=float(g[0]["ra_deg"]),
            dec=float(g[0]["dec_deg"]),
            aliases=[r["number"] for r in g],
        )
    path = out / "mapping.json"
    if path.exists() and json.loads(path.read_text()) != result:
        raise ValueError("Frozen mapping changed")
    write_json(path, result)
    write_json(out / "association_edges.json", edges)
    print(
        "validated",
        len(edges),
        len(result),
        Counter(len(g["aliases"]) for g in result.values()),
    )


if __name__ == "__main__":
    import sys

    inventory(Path(sys.argv[1]))
