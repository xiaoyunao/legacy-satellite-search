"""Build a private, one-row-per-concentration scientific manuscript and catalogue."""

import argparse, csv, json, shutil
from collections import Counter
from pathlib import Path
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

CASES = (
    "086",
    "076",
    "127",
    "096",
    "104",
    "049",
    "095",
    "035",
    "014",
    "115",
    "022",
    "040",
    "019",
    "010",
    "137",
)


def read(p):
    return json.loads(Path(p).read_bytes())


def tex(s):
    return (
        str(s)
        .replace("_", r"\_")
        .replace("%", r"\%")
        .replace("&", r"\&")
        .replace("#", r"\#")
    )


def num(x, n=2):
    return "--" if x is None else f"{x:.{n}f}"


def plot_fig(fig, src, stem, caption):
    fig.tight_layout()
    fig.savefig(src / "figures" / (stem + ".pdf"), bbox_inches="tight")
    plt.close(fig)
    return graphic(stem, caption)


def graphic(stem, caption):
    return (
        "\\begin{figure}[htbp]\\centering\\includegraphics[width=.98\\linewidth]{figures/"
        + stem
        + "}\\caption{"
        + caption
        + "}\\end{figure}\n"
    )


def parse(f):
    return list(csv.DictReader(open(f)))


def paper(root, partial=False):
    base = root / "source"
    evid = root / "evidence"
    base.mkdir(exist_ok=True)
    for filename in ("dr11.tex", "references.bib"):
        shutil.copyfile(Path("manuscript") / filename, base / filename)
    files = sorted((evid / "objects").glob("DR11-C*.json"))
    items = {f.stem: read(f) for f in files}
    rows = [v["row"] for v in items.values()]
    criteria = read(evid / "criteria.json")
    mapping = read(evid / "mapping.json")
    if not partial:
        assert len(items) == 139 and items.keys() == mapping.keys()
        assert len({s for r in rows for s in r["review_aliases"].split("|")}) == 161
    archive = next(root.parent.glob("post_review_analysis_*/science_master.csv"))
    orig = {r["number"]: r for r in parse(archive)}
    for cid, obj in items.items():
        r, e = obj["row"], obj["evidence"]
        q = [
            (v["control_tail"], arm, v)
            for arm, v in e["phot"].items()
            if v.get("status") == "measured" and v["control_n"] >= 8 and arm != "delve"
        ]
        # Name catalogues explicitly if calibrated under an alternative telescope.
        if q and r["independent_catalog"] == "cadc":
            r["independent_catalog"] = e["native"]["g"].get("collection", "CADC")
        if not r["identity"] and e["bounds"][1] > 0.08:
            r["ambiguity"] = "Distance support reaches fitted grid boundary"
        if not r["identity"] and e["bounds"][0] > 0.25:
            r["ambiguity"] += "; radius sensitive to fitted bounds"
    with (root / "candidates.csv").open("w") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        for r in rows:
            writer.writerow(
                {k: round(v, 7) if isinstance(v, float) else v for k, v in r.items()}
            )
    n = len(rows)
    n_multi = sum(r["multimodal"] for r in rows)
    independent = [r for r in rows if r["independent_tail"] is not None]
    n_elig = sum(r["automatic_eligibility"] == "pass" for r in rows)
    xgal = sum(r["secure_extragalactic"] for r in rows)
    archive_matches = read(evid / "targets.json")
    unique_nonstellar = [
        t
        for t in archive_matches
        if t.get("ZWARN") == 0
        and t.get("SPECTYPE") in ("GALAXY", "QSO")
        and t["Z"] > 0.003
        and t["DELTACHI2"] > 25
    ]
    pos = sum(r["conclusion"].startswith("Independent") for r in rows)
    (base / "abstract_result.tex").write_text(
        f"At the adopted evidence threshold, no additional concentration establishes a new resolved stellar system. {n_multi} concentrations retain competitive distance modes. Secure extragalactic redshifts identify {len(unique_nonstellar)} distinct projected contaminants. The recovered systems and individual foreground assignments demonstrate the difference between detection and population membership.\n"
    )
    lines = [
        f"The {n} concentrations contain two positional and distance associations in the pinned literature compilation \\cite{{pace}}. Muñoz 1 and UNIONS 2 provide tests of interpretation within the search. The other {n-2} lack a compatible identity in that roster. "
    ]
    if (evid / "identity.json").exists():
        ident = read(evid / "identity.json")
        lines.append(
            f"We compared all positions with {ident['catalog_size']:,} Gaia clusters and associations \\cite{{hunt}}. {ident['within_arcmin']} lie within one arcminute of a catalogue center and {ident['within_r50']} fall within a projected half-number radius. A positional overlap alone does not establish membership. The archive also preserves the nearest large-galaxy environment."
        )
    lines.append(
        f"Of the full sample, {n_elig} have at least one branch satisfying the original joint criteria. Independent catalogues provide usable matched-aperture comparisons for {len(independent)} concentrations. In {pos} unpublished positions the best external distance is within 0.75 mag of the adopted mode and the local empirical tail is below 0.05. We retain these as follow-up targets. Optimizing the distance in overlapping sky apertures limits the interpretation of that tail."
    )
    top = sorted(independent, key=lambda r: r["independent_tail"])[:5]
    if n and independent:
        min_tail = min(r["independent_tail"] for r in independent)
        lines.append(
            f"For comparison, a Bonferroni per-object level corresponding to a 0.05 family error budget across {n} concentrations is {0.05/n:.5f}. The smallest reported finite-control tail is {min_tail:.4f}; correlated control apertures further limit calibration."
        )
    if top:
        lines.append(
            "The smallest conditional comparison tails are "
            + ", ".join(
                tex(r["id"])
                + f" ({tex(r['independent_catalog'])}, {r['independent_tail']:.3f})"
                for r in top
            )
            + "."
        )
    discordant = []
    for cid, obj in items.items():
        e, r = obj["evidence"], obj["row"]
        if r["conclusion"].startswith(("Independent", "Published")):
            continue
        for arm, h in e["phot"].items():
            if (
                arm != "delve"
                and h.get("control_n", 0) >= 8
                and h["control_tail"] < 0.05
                and abs(h["best_dm"] - e["modes"][0]["peak_dm"]) <= 0.75
            ):
                discordant.append(
                    f"{cid} ({arm.upper()}, {h['control_k']}/{h['control_n']})"
                )
    if discordant:
        lines.append(
            "Catalogues can disagree over which distance is preferred. At "
            + ", ".join(discordant)
            + ", one independent arm supports the native distance, but the arm with the strongest optimized excess favors another distance. These cases are excluded from the count of consistent strongest external detections."
        )
    supported = sorted(
        (r for r in independent if r["conclusion"].startswith("Independent")),
        key=lambda r: r["independent_tail"],
    )
    if supported:
        lines.append(r"\subsection{Concentrations with independent sequence support}")
        for r in supported[:5]:
            e = items[r["id"]]["evidence"]
            h = min(
                (
                    v
                    for k, v in e["phot"].items()
                    if k != "delve"
                    and v.get("status") == "measured"
                    and v["control_n"] >= 8
                ),
                key=lambda v: v["control_tail"],
            )
            j = int(np.argmin(np.abs(np.asarray(h["dms"]) - e["modes"][0]["peak_dm"])))
            on, off = h["counts"][j]
            lines.append(
                f"{r['id']} ({tex(r['review_aliases'])}) has a {tex(r['independent_catalog'])} concentration at a compatible distance. At the DR11 mode the central and comparison apertures contain {on} and {off} sequence-selected stars in {h['area_on']:.1f} and {h['area_off']:.1f} square arcmin. Across the scanned distances, {h['control_k']} of {h['control_n']} local comparisons reach its score. The conditional DR11 fit gives $D={r['distance_kpc']:.1f}$ kpc and $r_h={r['rh_pc']:.1f}$ pc. Photometry to $g_0={r['g5_target']:.1f}$ at {r['target_seeing_arcsec']:.2f} arcsec tests its predicted faint sequence."
            )
            for arm, other in e["phot"].items():
                if (
                    arm in ("ps1", "sdss", "cadc")
                    and other is not h
                    and other.get("status") == "measured"
                    and other.get("control_n", 0) >= 8
                    and abs(other["best_dm"] - e["modes"][0]["peak_dm"]) <= 0.75
                ):
                    lines.append(
                        f"A second telescope ({tex(other.get('source',arm) if arm=='cadc' else arm.upper())}) favors a compatible distance modulus of {other['best_dm']:.2f}; {other['control_k']}/{other['control_n']} matched apertures reach its optimized score. The same foreground stars can contribute in both surveys."
                    )
        if (base / "figures/supporting_sequences.pdf").exists():
            lines.append(
                graphic(
                    "supporting_sequences",
                    "The three best local independent-sequence comparisons among previously unmatched targets. Gray and burgundy symbols mark outer-field and central stars. Green shows the favored DR11 locus and distance; the mask in the middle panel limits the area comparison. The right panel records the number of matched apertures reaching the best target score.",
                )
            )
    lines.append("\\subsection{Distances and individual stellar memberships}")
    select = []
    for suffix in CASES:
        cid = "DR11-C" + suffix
        if cid not in items:
            continue
        r, e = items[cid]["row"], items[cid]["evidence"]
        m = e["modes"][0]
        select.append(r)
        txt = r"\paragraph{" + cid + " (" + tex(r["review_aliases"]) + ").} "
        aliases = e["raw_aliases"]
        if suffix == "086":
            txt += r"The concentration lies at the published Muñoz 1 position \cite{munoz}. The published stellar velocities of $-123.2\pm23.9$ and $-140.2\pm2.0$ km s$^{-1}$ map to two distinct contributors across four historical entries. Only the second is in the reported kinematic sample. Independent deep photometry found $D=45\pm5$ kpc, $r_h=7$ pc and $M_V=-0.4\pm0.9$, while the published systemic velocity is $-137\pm4$ km/s. The older foreground-versus-Ursa-Minor comparison tested the host hypothesis without conditioning on the compact cluster. "
        if suffix == "076":
            txt += r"The center is 0.35 arcmin from UNIONS 2 \cite{unions}. Deep UNIONS photometry gives $D=40\pm5$ kpc, $r_h=5\pm1$ pc and $M_V=+0.4^{+0.6}_{-0.9}$. Its recovery tests the sensitivity to systems whose luminosities are carried mainly by faint stars. "
        if suffix == "127":
            ds = np.array(e["nodes"])
            p = np.array(e["joint_mass"])
            p0 = np.array(e["gr_mass"])
            near = (ds >= 15.0) & (ds <= 16.75)
            far = (ds >= 19.5) & (ds <= 21.0)
            txt += f"The separate archived fits to the same concentration gave 13 and 112 kpc. Sixteen high-probability stars coincide. With common data the posterior mass in $15\\leq\\mu\\leq16.75$ changes from {p0[near].sum():.4g} to {p[near].sum():.4g}, while the mass in $19.5\\leq\\mu\\leq21$ changes from {p0[far].sum():.4g} to {p[far].sum():.4g}. "
        if suffix in ("096", "104"):
            txt += f"The earlier geometric PS1 excess-to-counting-noise ratio was {4.43 if suffix=='096' else 3.30:.2f}. "
        if suffix == "049":
            txt += "Three earlier Gaia contributors had a common-mean chi-square of 1.93 for four degrees of freedom. We tested them in a mixture permitting individual interlopers and requested independent southern imaging. "
        if suffix == "014":
            txt += "The former 75 kpc common-motion estimate implied a heliocentric transverse speed near 1,029 km/s. "
        if suffix == "040":
            txt += "Two secure stellar velocity fits disagree by 106 km/s. "
        txt += f"The adopted mode places the concentration at {r['distance_kpc']:.1f} kpc with $r_h={r['rh_pc']:.1f}$ pc, under the stellar-population hypothesis. The mode contains {r['mode_mass']:.3f} of the updated probability. "
        if len(e["modes"]) > 1 and e["modes"][1]["mass"] > 0.015:
            alt = e["modes"][1]
            txt += f"The next mode peaks at $\\mu={alt['peak_dm']:.2f}$ with mass {alt['mass']:.3f}. "
        txt += f"At the favored node, the expected number of members in the aperture changes from {e['prior_members']:.1f} to {e['updated_members']:.1f}. "
        if r["gaia_used"]:
            txt += f"The astrometric log evidence increment is {r['gaia_log_factor']:.2f} from {r['gaia_used']} quality matches. Its field comparison gives {num(r['gaia_tail'],3)}. "
            if suffix in ("014", "049", "104", "095", "035", "115", "022", "040"):
                affected = sorted(
                    e.get("gaia_sources", []),
                    key=lambda a: a["p_final"] - a["p_initial"],
                )[:2]
                for star in affected:
                    txt += f"A source with parallax ${num(star['parallax'])}\\pm{num(star['parallax_err'])}$ mas changes from membership {star['p_initial']:.2f} to {star['p_final']:.2f}. "
        if suffix in ("014", "049") and "vhel_tangent" in m:
            txt += f"The posterior mean motion at this distance implies {m['vhel_tangent']:.0f} km/s heliocentric and {m['vGC_tangent']:.0f} km/s in the projected Galactocentric frame. Both depend on which stars belong. "
            if "vhel_interval" in m:
                vh, vg = m["vhel_interval"], m["vGC_interval"]
                txt += f"The propagated 16th--84th percentiles span {vh[0]:.0f}--{vh[-1]:.0f} and {vg[0]:.0f}--{vg[-1]:.0f} km/s respectively. "
        if r["ra_deg"] and suffix in ("104", "096", "115", "022", "127", "049"):
            for arm in ("ps1", "sdss", "cadc"):
                h = e["phot"].get(arm, {})
                if h.get("status") == "measured":
                    j = int(np.argmin(np.abs(np.asarray(h["dms"]) - m["peak_dm"])))
                    on, off = h["counts"][j]
                    facility = h.get("source") if arm == "cadc" else arm.upper()
                    txt += f"{tex(facility)} gives {on} central and {off} field sequence stars in {h['area_on']:.1f} and {h['area_off']:.1f} square arcmin. The external score peaks at $\\mu={h['best_dm']:.2f}$. After scanning distance, {h['control_k']}/{h['control_n']} control apertures reach the central score. "
                elif arm == "ps1":
                    txt += (
                        "The PS1 remeasurement is limited by "
                        + tex(h.get("status", "missing support").replace("_", " "))
                        + ". "
                    )
        if suffix in ("095", "035"):
            txt += (
                "Its automated branch assessment is "
                + r["automatic_eligibility"]
                + ". "
            )
            if r["automatic_eligibility"] != "pass":
                txt += (
                    "Recorded failures include "
                    + tex(", ".join(e["cut_failures"][:5]))
                    + ". "
                )
        if suffix in ("019", "010", "115", "137", "040"):
            for t in e["spec"]:
                first = t["matches"][0]
                txt += f"DESI classifies TARGETID {t['target']} as {tex(t['SPECTYPE'])} at $z={t['Z']:.5f}$ (warning {int(t['ZWARN'])}, $\\Delta\\chi^2={t['DELTACHI2']:.1f}$). "
                if suffix == "040":
                    src = next(
                        (
                            a
                            for a in e.get("gaia_sources", [])
                            if a["source"] == first["contributor"]
                        ),
                        None,
                    )
                    txt += f"Its measured velocity is ${first['VRAD']:.1f}\\pm{first['VRAD_ERR']:.1f}$ km/s and [Fe/H] is {first['FEH']:.2f}. "
                    if src:
                        txt += f"The identical native source matches Gaia parallax ${num(src['parallax'])}\\pm{num(src['parallax_err'])}$ mas; final membership is {src['p_final']:.3f}. "
                    else:
                        txt += "The same native source has no Gaia match in the fitted sample. "
            if e.get("rv_tests"):
                jj = int(np.argmin(abs(np.array(e["nodes"]) - m["peak_dm"])))
                for trial in e["rv_tests"]:
                    pp = trial["post"][jj]
                    txt += f"At {trial['binary_kms']:.0f} km/s binary broadening the individual velocity-updated memberships are {pp[0]:.3f} and {pp[1]:.3f}, in source-index order. "
                txt += "These two spectra cannot determine an internal dispersion. "
        if suffix == "049":
            im = e["phot"].get("cadc", {})
            if im.get("status") == "measured":
                txt += f"The independent sequence statistic peaks at $\\mu={im['best_dm']:.2f}$, with {im['control_n']} matched comparison apertures. "
            for b, h in e["native"].items():
                if h.get("status") == "measured":
                    txt += f"{tex(h['collection'])} {b} reaches {h['depth5_dereddened']:.2f} mag at seeing {h['seeing_arcsec']:.2f} arcsec. "
                else:
                    txt += f"The independent {b} image has outcome {tex(h.get('reason',h['status']).replace('_',' '))}. "
        txt += f"An observation reaching $g={r['g5_target']:.1f}$ and $r={r['r5_target']:.1f}$ at {r['target_seeing_arcsec']:.2f} arcsec would probe the lower sequence. "
        lines.append(txt)
    lines.append(
        r"\begin{table}[htbp]\centering\small\caption{Conditional physical parameters of the diagnostic concentrations. Limits enclose the central 68 percent within the favored distance basin.}\begin{tabular}{lrrrr}\toprule Concentration & $D$ (kpc) & $r_h$ (pc) & $M_V$ & Mode mass\\ \midrule"
    )
    for r in select:
        lines.append(
            f"{r['id']} & {r['distance_kpc']:.1f} & {r['rh_pc']:.1f} & {num(r['MV'])} & {r['mode_mass']:.2f} "
            + r"\\"
        )
    lines.append(r"\bottomrule\end{tabular}\end{table}")
    for combo in (("127", "014"), ("096", "104"), ("049", "040"), ("076", "086")):
        stems = [
            "DR11-C" + s
            for s in combo
            if (base / "figures" / ("DR11-C" + s + ".pdf")).exists()
        ]
        if stems:
            lines.append(
                r"\begin{figure}[htbp]\centering"
                + "".join(
                    "\\includegraphics[width=.98\\linewidth]{figures/" + s + "}\\par\n"
                    for s in stems
                )
                + r"\caption{Local CMD (left), spatial distribution (middle), and distance probability (right). Gray dots are outer-field stars. The color scale gives updated membership. Red solid and blue dashed loci show the strongest and next distance peaks. Gray and burgundy curves use native two-band and updated information, respectively.}\end{figure}"
            )
    if (base / "figures/spectra.pdf").exists():
        lines.append(
            graphic(
                "spectra",
                "Observed DESI spectra. Blue, red and ochre are the three cameras; curves show inverse-variance smoothing over four spectral pixels. Flux-density units are $10^{-17}$ erg s$^{-1}$ cm$^{-2}$ Angstrom$^{-1}$. Labels give the archived identity, Redrock class and redshift.",
            )
        )
    from scripts.v19_paper_diagnostics import checks, selection

    lines.extend(checks(base, evid, items))
    if (base / "figures/external_cmd.pdf").is_file():
        lines.append(
            graphic(
                "external_cmd",
                "Independent detections at fixed DR11 positions. Left: gray comparison-field stars, burgundy central stars, and the green population locus at the DR11 distance. Center: two-band support and the same apertures. Right: external count statistic versus trial distance, with the adopted DR11 mode marked by a dashed vertical line. Numbers count local comparison apertures reaching the optimized central score.",
            )
        )
    if (base / "figures/spectra.pdf").exists():
        import subprocess, re

        pages = int(
            re.search(
                r"Pages:\s+(\d+)",
                subprocess.check_output(
                    ["pdfinfo", str(base / "figures/spectra.pdf")], text=True
                ),
            ).group(1)
        )
        for pg in range(2, pages + 1):
            lines.append(
                r"\begin{figure}[htbp]\centering\includegraphics[page="
                + str(pg)
                + r",width=.95\linewidth]{figures/spectra}\caption{Additional observed DESI spectra, with the same flux units and camera colors.}\end{figure}"
            )
    (base / "objects.tex").write_text("\n\n".join(lines))
    sel = [
        r"The frozen set of 67 literature objects yields 49 spatial responses and 40 with joint position and distance agreement. For $3\leq r_h<15$ pc the corresponding counts are 5/17 and 3/17. For $15\leq r_h<30$ pc they are 11/13 and 9/13. Combining the two bins gives 16/30 and 12/30. These ratios describe the named comparison objects. They mix luminosity, angular extent, foreground density and the historical selection of already known systems."
    ]
    plt.rcParams.update({"font.size": 9})
    fig, (a, b) = plt.subplots(1, 2, figsize=(8, 3.1))
    for ii, rr in enumerate(rows):
        col = (
            "#9d3853"
            if rr["identity"]
            else "#2c7068" if rr["automatic_eligibility"] == "pass" else ".68"
        )
        if rr["MV"] is not None:
            a.errorbar(
                rr["distance_kpc"],
                rr["MV"],
                xerr=[
                    [rr["distance_kpc"] - rr["distance_lo"]],
                    [rr["distance_hi"] - rr["distance_kpc"]],
                ],
                yerr=[[rr["MV"] - rr["MV_lo"]], [rr["MV_hi"] - rr["MV"]]],
                fmt=".",
                color=col,
                alpha=0.55,
                ms=4,
                lw=0.4,
            )
            b.errorbar(
                rr["rh_pc"],
                rr["MV"],
                xerr=[
                    [max(0, rr["rh_pc"] - rr["rh_lo"])],
                    [max(0, rr["rh_hi"] - rr["rh_pc"])],
                ],
                yerr=[[rr["MV"] - rr["MV_lo"]], [rr["MV_hi"] - rr["MV"]]],
                fmt=".",
                color=col,
                alpha=0.5,
                ms=4,
                lw=0.4,
            )
    for ax in (a, b):
        ax.invert_yaxis()
        ax.set_xscale("log")
        ax.set_ylabel("Conditional absolute V magnitude")
    a.set_xlabel("Distance (kpc)")
    b.set_xlabel("Circularized half-light radius (pc)")
    sel.append(
        plot_fig(
            fig,
            base,
            "population",
            "One point per retained concentration. Gray denotes visual retention alone, green a qualifying automatic mode, and burgundy a recognized system. Bars indicate within-basin uncertainty. Observed light is conditional on stellar membership and on 90 percent morphology retention.",
        )
    )
    fig, (sky, lum) = plt.subplots(1, 2, figsize=(8, 3.0))
    for select, col, label in [
        (rows, ".65", "All visually retained"),
        (
            [r for r in rows if r["automatic_eligibility"] == "pass"],
            "#2c7068",
            "With qualifying mode",
        ),
    ]:
        sky.scatter(
            [r["ra_deg"] for r in select],
            [r["dec_deg"] for r in select],
            color=col,
            s=7,
            alpha=0.7,
            label=label,
        )
        lum.hist(
            [r["MV"] for r in select if r["MV"] is not None],
            bins=np.arange(-8, 5.1, 0.5),
            histtype="step",
            lw=1.4,
            color=col,
            label=label,
        )
    sky.set(xlabel="Right ascension (deg)", ylabel="Declination (deg)", xlim=(360, 0))
    lum.set(
        xlabel="Conditional absolute V magnitude", ylabel="Concentrations per 0.5 mag"
    )
    lum.legend(fontsize=7)
    sel.append(
        plot_fig(
            fig,
            base,
            "sample",
            "Positions and conditional luminosity counts in the visually retained sample (gray) and its subset with a qualifying automatic mode (green). These observed counts have no correction for completeness or contamination.",
        )
    )
    obs = []
    for cid, item in items.items():
        record = orig[mapping[cid]["anchor"]]
        depth = json.loads(record.get("joint_depth") or "[]")
        seeing = json.loads(record.get("joint_seeing") or "[]")
        if len(depth) == len(seeing) == 2 and all(
            x is not None and np.isfinite(x) and x > 0 for x in depth + seeing
        ):
            obs.append((depth, seeing, item["row"]["automatic_eligibility"] == "pass"))
    if obs:
        fig, (a, b) = plt.subplots(1, 2, figsize=(8, 3.05))
        for ax, ix, title in [
            (a, 0, "Point-source depth (mag)"),
            (b, 1, "PSF FWHM (arcsec)"),
        ]:
            vals = np.array([v[ix] for v in obs])
            for j, (color, band) in enumerate([("#247575", "g"), ("#a54c48", "r")]):
                x = np.sort(vals[:, j])
                ax.step(
                    x,
                    np.arange(1, len(x) + 1) / len(x),
                    where="post",
                    lw=1.4,
                    color=color,
                    label=band,
                )
            ax.set(
                xlabel=title, ylabel="Cumulative fraction of positions", ylim=(0, 1.02)
            )
            ax.legend(fontsize=8)
        sel.append(
            plot_fig(
                fig,
                base,
                "conditions",
                f"Native catalog observing conditions at {len(obs)} fixed positions with both measurements. Each object contributes once in each band. The curves show the observed sample, without any sky-area weighting.",
            )
        )
    near = [r["MV"] for r in rows if r["distance_kpc"] < 40 and r["MV"] is not None]
    far = [r["MV"] for r in rows if r["distance_kpc"] >= 80 and r["MV"] is not None]
    if near and far:
        sel.append(
            f"The {len(near)} near ($D<40$ kpc) concentrations with luminosity estimates have median $M_V={np.median(near):.2f}$, compared with {np.median(far):.2f} among {len(far)} at $D\\geq80$ kpc. Distance enters the conversion to absolute luminosity and to physical radius. A magnitude-limited selection and distance-mode ambiguity can generate this pattern without two intrinsic populations."
        )
    sel.append(
        "In three native CCD backgrounds at 100 kpc, 39 of 144 planted populations yielded a spatial recovery and 28 reached the available postselection endpoint. The realized populations are shared across backgrounds; they provide 48 independent stellar realizations. The crossed-resampling 95 percent interval for the spatial fraction is 0.146--0.403. No blank background passed the final stage in three trials."
    )
    inj = [read(f) for f in sorted((evid / "injections").glob("*.json"))]
    faults = Counter()
    combinations = Counter()
    sel.append(
        r"\begin{table}[htbp]\centering\scriptsize\caption{Downstream losses in real CCD trials. Failure counts can overlap. The last column lists failed numerical tests across truth-position modes.}\begin{tabular}{lrrrrp{.39\linewidth}}\toprule Sky & Trial & $r_h$ & Realized $M_V$ & Used & Failed tests \\ \midrule"
    )
    for t in inj:
        i = t["input"]
        bad = sorted(
            {
                k
                for m in t["modes"]
                if m.get("truth_position_match") and m.get("in_domain")
                for k, v in m.get("criteria", {}).items()
                if not v
            }
        )
        faults.update(bad)
        combinations[tuple(bad)] += 1
        sel.append(
            f"{i['site'].split('_')[-1]} & {i['trial']} & {i['rh_pc']} & {float(i['realized_MV_proxy']):.2f} & {i['N_used']} & "
            + tex(", ".join(k.replace("_", " ") for k in bad))
            + r"\\"
        )
    sel.append(r"\bottomrule\end{tabular}\end{table}")
    if inj:
        sel.append(
            "Across these "
            + str(len(inj))
            + " measured losses, the nonexclusive criteria are "
            + ", ".join(
                tex(k.replace("_", " ")) + f" ({v})" for k, v in faults.most_common()
            )
            + ". These counts index trials with at least one truth-position, in-domain mode failing that test. Multiple modes within a trial can fail different tests."
        )
    if inj:
        counts = [
            f"{ncase} with "
            + (
                " and ".join(k.replace("_", " ") for k in keys)
                or "no identified failure"
            )
            for keys, ncase in combinations.most_common()
        ]
        sel.append(
            "Counting trials once gives "
            + ", ".join(counts)
            + ". The image-contrast criterion tests whether a point-source excess is also present in extended-source counts; the drop-three criterion tests sensitivity to the highest-weight sources."
        )
    sel.extend(selection(base, evid, items, inj))
    (base / "selection.tex").write_text("\n\n".join(sel))
    (base / "conclusions.tex").write_text(
        f"The frozen imaging search and subsequent visual assessments leave {n} stellar concentrations. Two have published counterparts. Joint modeling distinguishes alternative distances in some positions and leaves {n_multi} with a secondary mode of at least ten percent mass separated by at least 0.75 mag. Individual DESI redshifts and Gaia parallaxes identify interlopers in visually plausible overdensities. Finite controls, local background sensitivity and the available depth limit discovery claims. None of the remaining positions currently satisfies the preregistered family-wide photometric evidence standard. The compact end of the benchmark recovers only five spatial signals among 17 objects below 15 pc. These measured losses set the scope for a future population analysis."
    )
    appendix = [
        r"\clearpage\appendix\section{Object evidence and alternative distances}\label{appendix:objects}",
        r"Identifiers refer to the frozen reference coordinates. F01--F48 index the final PDF pages in order. Each row preserves all review aliases. Masses use the common distance grid and the two background prescriptions. The columns list favored and secondary distance peaks in mag with their integrated probabilities, the expected current members, and approximate forecast members in the same aperture. Per-source identities, raw evidence and stochastic realizations remain in the private archive.",
        r"\small\begin{longtable}{llrrrrrr}\toprule ID & Visually retained entries & $\mu_1$ & $P_1$ & $\mu_2$ & $P_2$ & $N$ & $N_{\rm deep}$\\ \midrule\endhead",
    ]
    for r in rows:
        e = items[r["id"]]["evidence"]
        m = e["modes"]
        alt = m[1] if len(m) > 1 else {}
        appendix.append(
            f"{r['id']} & {tex(r['review_aliases'])} & {m[0]['peak_dm']:.2f} & {m[0]['mass']:.2f} & {num(alt.get('peak_dm'))} & {num(alt.get('mass'))} & {r['expected_members']:.1f} & {r['expected_target_members']:.0f} "
            + r"\\"
        )
    appendix.append(r"\bottomrule\end{longtable}\normalsize")
    from scripts.v19_paper_diagnostics import appendix_entries

    appendix.extend(appendix_entries(items))
    (base / "appendix.tex").write_text("\n".join(appendix))
    draft = (
        (base / "dr11.tex")
        .read_text()
        .replace(
            r"\bibliographystyle", r"\input{appendix}" + "\n" + r"\bibliographystyle"
        )
    )
    (base / "dr11.tex").write_text(draft)
    return dict(
        objects=n,
        known=2,
        eligible=n_elig,
        multimodal=n_multi,
        astro_used=sum(r["gaia_used"] > 0 for r in rows),
        independent_controls=len(independent),
        independent_local_support=pos,
        spectra=len(archive_matches),
        extragalactic=len(unique_nonstellar),
        injection_loss_trials=len(inj),
        overlapping_loss_counts=dict(faults),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument("--partial", action="store_true")
    a = p.parse_args()
    print(json.dumps(paper(a.root, a.partial), indent=2))
