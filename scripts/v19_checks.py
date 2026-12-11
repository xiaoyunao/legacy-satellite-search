"""Independent reference matches and consistent recovery, control and archive checks."""

from pathlib import Path
import csv, sys, json, hashlib
import numpy as np
from astropy.coordinates import SkyCoord
from scripts.v18_objects import read, read_csv, write_json
from scripts.v19_inventory import MASTER, PREV


def main(out):
    target = out / "checks"
    target.mkdir(exist_ok=True)
    groups = read(out / "mapping.json")
    rows = {r["number"]: r for r in read_csv(MASTER)}
    entries = []
    for line in (out / "hunt.tsv").read_text().splitlines():
        cols = line.split("\t")
        if len(cols) != 4:
            continue
        try:
            entries.append(
                [cols[0].strip(), float(cols[1]), float(cols[2]), float(cols[3])]
            )
        except ValueError:
            continue
    assert len(entries) > 7100
    sky = SkyCoord([v[1] for v in entries], [v[2] for v in entries], unit="deg")
    matches = {}
    for cid, g in groups.items():
        sep = SkyCoord(g["ra"], g["dec"], unit="deg").separation(sky).deg
        nearest = int(np.argmin(sep))
        r = rows[g["anchor"]]
        matches[cid] = dict(
            name=entries[nearest][0],
            sep_arcmin=float(60 * sep[nearest]),
            within_r50=[
                entries[i][0]
                for i in np.flatnonzero(sep <= np.array([v[3] for v in entries]))
            ],
            sga=r["sga"],
            normalized_host_radius=r["sga_radius"],
        )
    write_json(
        target / "identity.json",
        dict(
            catalog_size=len(entries),
            within_arcmin=sum(v["sep_arcmin"] <= 1 for v in matches.values()),
            within_r50=sum(bool(v["within_r50"]) for v in matches.values()),
            sha256=hashlib.sha256((out / "hunt.tsv").read_bytes()).hexdigest(),
            objects=matches,
        ),
    )
    checks = {}
    for f in sorted((out / "fits").glob("control-*.json")):
        v = read(f)
        a = v["conditional_backgrounds"][0]
        mo = out / "motion" / f.name
        if not mo.is_file():
            continue
        m = read(mo)
        nodes = np.asarray(m["nodes"])
        z = np.mean(
            [[v[1] for v in b["dm_nodes"]] for b in v["conditional_backgrounds"]],
            axis=0,
        )
        logw = np.log(z + 1e-300) + sum(
            np.array(m[k])
            for k in (
                "colour_log_factor",
                "astrometric_log_factor",
                "spectral_log_factor",
            )
        )
        probs = np.exp(logw - logw.max())
        probs /= probs.sum()
        checks[f.stem] = dict(
            name=rows[f.stem[8:]]["known_control"] or "rejected",
            literature_dm=rows[f.stem[8:]]["known_dm"],
            gr_dm=a["dm"][1],
            joint_peak_dm=nodes[np.argmax(probs)],
            gr_members=a["expected_members"],
            gr_log_evidence=a["log_evidence_vs_field"],
            gr_rh_pc=a["rh_pc"],
            quadrature_change=a["richness_quadrature_delta_log_z"],
            gaia_n=len(m.get("used_ids", [])),
            excluded=len(m["excluded_ids"]),
            joint_dm_edge=float(probs[0] + probs[-1]),
        )
    write_json(target / "validation.json", checks)
    i = read_csv(PREV / "analysis/saved_injections.csv")
    write_json(target / "injection_population.json", i)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
