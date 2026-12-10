"""Create one evidence report and its private explanatory plots."""

import argparse
import json
from pathlib import Path
import textwrap

from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy_healpix import HEALPix
import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter, ScalarFormatter
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

from ls_satsearch.run import read_csv, write_csv
from scripts.v14_post_review import DATA, read
from scripts.v14_qualified_aitoff import axes_map


def records(path):
    return {r["stratum"]: r for r in read_csv(path)}


def numeric(row, key):
    x = json.loads(row[key] or "null")
    return np.asarray(x, dtype=float) if x else None


def report(work, out, known):
    s = read(out / "analysis_summary.json")
    sel = read(out / "selection_summary.json")
    reg = records(known)
    c = s["counts"]
    rows = [
        r
        for r in read_csv(out / "science_master.csv")
        if r["assessment"] == "1" and r["science_state"] != "known_positive_control"
    ]
    unique = {}
    for r in rows:
        key = r["statistical_unit"]

        def priority(x):
            return (
                x["common_automatic_selection"] == "passes_frozen_joint_criteria",
                x["fit_inference_status"] == "measured",
                float(x["drop3"] or 0),
                float(x["C_TS"] or 0),
            )

        if key not in unique or priority(r) > priority(unique[key]):
            unique[key] = r
    distinct = list(unique.values())
    members = []
    vectors = []
    bins = np.arange(13, 24.01, 0.5)
    for r in distinct:
        file = work / "members" / (r["number"] + ".npz")
        if not file.is_file():
            continue
        with np.load(file, allow_pickle=False) as arr:
            p = arr["probability"]
            for i, b in enumerate("gr"):
                v = np.histogram(arr["gr"][:, i], bins, weights=p)[0]
                if b == "g":
                    vectors.append(v / max(v.sum(), 1e-9))
                for lo, hi, count in zip(bins[:-1], bins[1:], v, strict=True):
                    members.append(
                        dict(
                            number=r["number"],
                            band=b,
                            dereddened_mag_lo=lo,
                            dereddened_mag_hi=hi,
                            expected_members=count,
                            selection="DR11 photometric aperture, posterior membership weights",
                        )
                    )
    if members:
        write_csv(out / "member_magnitude_distributions.csv", members)
    if vectors:
        vectors = np.asarray(vectors)
    ruler = "#244959"
    brick = "#8b4b38"
    plt.rcParams.update(
        {
            "font.size": 10,
            "axes.labelsize": 10,
            "axes.titlesize": 11,
            "figure.facecolor": "white",
        }
    )
    with PdfPages(
        out / "DR11_post_review_analysis.pdf",
        metadata={
            "Title": "DR11 stellar-system candidates and measured selection",
            "Author": "Legacy Satellite Search",
        },
    ) as pdf:

        def section(title, subtitle):
            fig = plt.figure(figsize=(8.27, 11.69))
            fig.text(
                0.09, 0.949, title, size=23, weight="semibold", color=ruler, va="top"
            )
            fig.text(0.09, 0.902, subtitle, size=10, color="#505e65", va="top")
            fig.lines.append(
                plt.Line2D(
                    [0.09, 0.91],
                    [0.877, 0.877],
                    transform=fig.transFigure,
                    color="#9baeb5",
                    lw=0.65,
                )
            )
            fig.text(
                0.09,
                0.038,
                "Legacy Satellite Search   |   DR11   |   10 December 2026",
                size=8,
                color="#52636a",
            )
            fig.text(0.91, 0.038, str(pdf.get_pagecount() + 1), size=8, ha="right")
            return fig

        def paragraph(fig, y, heading, body, width=96):
            fig.text(
                0.09, y, heading, size=12, weight="semibold", color=ruler, va="top"
            )
            lines = textwrap.wrap(body, width)
            fig.text(
                0.09, y - 0.029, "\n".join(lines), size=10, linespacing=1.45, va="top"
            )
            return y - 0.045 - 0.018 * len(lines)

        def finish(fig):
            pdf.savefig(fig)
            plt.close(fig)

        fig = section(
            "The retained DR11 sample",
            "Frozen discovery scope and current scientific identities",
        )
        y = paragraph(
            fig,
            0.844,
            "Survey and completed assessment",
            "The qualified WCS footprint spans 26,886.65 square degrees. All 6,891 registered fields are accounted for, including 30 with zero valid joint gr area. Of 407 catalogued positions, 243 were visually assessed. The 163 retains include two positive controls; 80 were rejected. The remaining 161 positions form this object analysis.",
        )
        y = paragraph(
            fig,
            y,
            "Physical associations",
            f"Shared production records or a majority of high-weight members were required to merge positions for counting. "
            f"There are {len(distinct)} counting units among the 161 retained non-controls. "
            f"The pinned LVDB and project literature comparison identifies {c.get('literature_match',0)} distance-compatible matches across {s['literature_compatible_counting_units']} units (Muñoz 1 and UNIONS 2), with {c.get('close_reference_or_environment',0)} additional nearby reference associations. "
            "Sky proximity and distance coincidence indicate an association to test. The master preserves every stable ID.",
        )
        y = paragraph(
            fig,
            y,
            "Common automatic criteria",
            f"{c.get('passes_frozen_joint_criteria',0)} rows satisfy the evaluable joint criteria, including {s['provisional_eligible_nonliterature_counting_units']} units without a compatible literature mode. {c.get('incomplete_common_criteria',0)} rows lack one or more common inputs. "
            "Human ratings record a visual judgment. Survey-wide scientific confirmation and population eligibility depend on measurable selection, host interpretation and independent evidence.",
        )
        sky = fig.add_axes(
            [0.095, max(0.095, y - 0.30), 0.81, 0.28], projection="aitoff"
        )
        path = (
            DATA
            / "runs/v14/human_review/final_private/qualified_aitoff/depth_raster.npz"
        )
        if path.is_file():
            with np.load(path) as f:
                hit = f["bits"] > 0
            h = HEALPix(nside=int(np.sqrt(len(hit) / 12)), frame="galactic")
            coords = h.healpix_to_skycoord(np.flatnonzero(hit)[::3])
            sky.scatter(
                -coords.l.wrap_at(180 * u.deg).rad,
                coords.b.rad,
                s=0.36,
                lw=0,
                c="#bfc9cc",
                rasterized=True,
            )
        pairs = SkyCoord(
            [float(r["ra_deg"]) for r in distinct],
            [float(r["dec_deg"]) for r in distinct],
            unit="deg",
        ).galactic
        sky.scatter(
            -pairs.l.wrap_at(180 * u.deg).rad,
            pairs.b.rad,
            s=10,
            c=ruler,
            edgecolor="white",
            lw=0.3,
        )
        axes_map(
            sky,
            (
                "Retained positions over the sampled qualified footprint"
                if path.is_file()
                else "Retained positions"
            ),
        )
        finish(fig)

        fig = section(
            "Conditional physical measurements",
            "Spatial concentration, colour–magnitude coherence and sparse stellar light",
        )
        example = []
        for r in sorted(
            distinct, key=lambda r: int(r["conditional_followup_rank"] or 999)
        ):
            dm = numeric(r, "new_dm_interval")
            mv = numeric(r, "new_MV_interval")
            rh = numeric(r, "new_radius_pc_interval")
            if (
                r["science_state"] == "locally_supported"
                and dm is not None
                and mv is not None
            ):
                example.append(
                    f"{r['number']} has DM {dm[1]:.2f}, r_h {rh[1]:.1f} pc and M_V {mv[1]:.1f} mag."
                )
            if len(example) == 4:
                break
        y = paragraph(
            fig,
            0.844,
            "Likelihood and priors",
            f"Common conditional fits were measured at {c.get('measured',0)} of 161 science positions. "
            "The marked Poisson likelihood conditions on the native gr selection and joint WCS mask. Uniform priors in distance modulus, log circularized radius, and a finite center box define local quadrature cells. Nonnegative selected-star richness has an exponential prior (scale 50). "
            "The two local background densities are conditional scenarios. Native DECam templates span 10 and 12 Gyr and two metallicities; the BASS analysis uses its validated gr template.",
        )
        y = paragraph(
            fig,
            y,
            "Examples and limits",
            " ".join(example)
            or "The private master contains the achieved inference status and limits for every object.",
        )
        y = paragraph(
            fig,
            y,
            "Integrated light",
            "Absolute V uses mass-aligned SDSS/DECam templates and the Lupton transform. Each draw includes membership, distance, template, the unseen Poisson-sampled IMF, and the assumed optical response. Separate 0.8, 0.9 and 1.0 morphology scenarios describe systematic sensitivity. "
            "Conditional summaries reflect the aperture, grid and assumed transfer function. "
            f"{s['fit_checks'].get('distance_or_radius_edge_mass_ge_0p45',0)} fits have at least 45% of their mass in the first or last distance or radius cell. These rows need wider independent constraints.",
        )
        fig.text(
            0.09,
            0.105,
            "Grey intervals show the central 68% conditional ranges. M_V uses the 0.9 morphology scenario.",
            size=8,
            color="#52636a",
        )
        axs = [fig.add_axes([x, 0.17, 0.33, 0.26]) for x in (0.12, 0.56)]
        for a, key, name in zip(
            axs,
            ("new_radius_pc_interval", "new_distance_kpc_interval"),
            ("Circularized radius (pc)", "Distance (kpc)"),
        ):
            for r in distinct:
                xx, yy = numeric(r, key), numeric(r, "new_MV_interval")
                if xx is None or yy is None:
                    continue
                a.plot(xx[[0, 2]], [yy[1]] * 2, color="#829198", alpha=0.22)
                a.plot([xx[1]] * 2, yy[[0, 2]], color="#829198", alpha=0.22)
                a.scatter(
                    xx[1],
                    yy[1],
                    s=10,
                    c=(
                        ruler
                        if r["common_automatic_selection"].startswith("passes")
                        else brick
                    ),
                    alpha=0.75,
                )
            a.set(xscale="log", xlabel=name, ylabel="Integrated M_V (mag)")
            a.invert_yaxis()
            if key == "new_distance_kpc_interval":
                lo, hi = a.get_xlim()
                a.set_xticks([v for v in (10, 20, 40, 80, 160, 320) if lo <= v <= hi])
                a.xaxis.set_major_formatter(ScalarFormatter())
                a.xaxis.set_minor_formatter(NullFormatter())
        finish(fig)

        fig = section(
            "External and passband evidence",
            "Astrometry, native optical residuals and a separate imaging survey",
        )
        y = paragraph(
            fig,
            0.843,
            "Gaia DR3 and public spectra",
            f"The Gaia cone was read for {c.get('Gaia_queried',0)} of 161 science positions. "
            f"{c.get('Gaia_informative',0)} have at least one informative photometric-contributor match and "
            f"{c.get('Gaia_common_motion_test',0)} have at least three for a common-motion comparison. Public DESI DR1 stellar measurements match contributors in {c.get('DESI_RVS_matched',0)} positions. The published compact-system member archive supplies matches in {c.get('Cerny_spectra_matched',0)}. The master retains individual flags and uncertainties. "
            "The fitted motion conditions on gr membership, tests correlated measurement errors, and compares equally sized local samples matched in apparent G. Correlation and parallax floors are sensitivity assumptions. Few usable velocities leave the intrinsic dispersion unconstrained.",
        )
        y = paragraph(
            fig,
            y,
            "Independent Pan-STARRS photometry",
            f"PS1 DR2 supplies {c.get('PS1_measured',0)} evaluable native CMD tests at the archived distances. "
            f"{c.get('PS1_outside_PanSTARRS_sky',0)} positions lie outside the PS1 sky. The comparison uses independent exposures, local annuli and a native PS1 template. The geometric aperture is an approximate control for the shallower PS1 catalog. "
            "A weak PS1 signal has limited power where the measured magnitude distribution truncates above the predicted main sequence. SDSS supplies "
            + str(c.get("SDSS_measured", 0))
            + " usable native CMD tests. CFHT follow-up appears where position-matched to verified earlier data. Other HSC, CFHT and DES/DELVE measurements remain unavailable. "
            f"At the archived distances, {c.get('PS1_conditional_excess_ge3',0)} PS1 and {c.get('SDSS_conditional_excess_ge3',0)} SDSS core excesses exceed three nominal counting scales. The tests have variable masks, foregrounds and power and are conditional on the LS discovery.",
        )
        q = s["colour_comparisons"]
        archive = s["archived_mode_outliers"]
        y = paragraph(
            fig,
            y,
            "Repeated i and z evidence",
            f"The archived retained-set ledger contains {q.get('i_saved_comparisons',0)} i and {q.get('z_saved_comparisons',0)} z comparisons, including {q.get('i_saved_outliers',0)} and {q.get('z_saved_outliers',0)} residuals beyond |3|. "
            f"{s['original_unique_source_band_pairs']} unique source-band pairs contribute. The frozen primary table counts {s['frozen_primary_colour_outlier_comparisons']:,} outlier comparisons across its characterized rows. The complete archive counts {archive.get('i',0)+archive.get('z',0):,} across {archive.get('modes',0)} mode evaluations. These measure repeated residuals rather than a count of stars. "
            f"At the refined modal solutions the native check measures {q.get('i_refined_measured',0)} i and {q.get('z_refined_measured',0)} z residuals. These bands share the gr-selected contributors; neighbour flags and native-calibration limitations remain attached. "
            "The north BASS rows carry an unavailable native i/z model state where appropriate.",
        )
        paragraph(
            fig,
            y,
            "Competing host interpretation",
            "At position 65, the same stars, aperture and center give TS 83.31 at DM 18.50 and 36.23 at the Ursa Minor DM 19.23. The contrast is 47.08; the four host-matched control positions span -0.11 to 0.00. The center and distance align with the known cluster Muñoz 1. Two contributors match its published spectroscopic catalog. Other retained distance modes at this location remain linked in the master.",
        )
        finish(fig)

        fig = section(
            "Known-system recovery",
            "Ordinary blind recovery on the frozen benchmark roster",
        )
        y = paragraph(
            fig,
            0.843,
            "What the benchmark measures",
            "The denominator requires both qualified central gr coverage and formal discovery distance. Position-plus-distance recovery requires a retained blind mode within 0.25 mag. Known identity is accounted for after the blind recovery. The named table retains template compatibility and failure stage.",
        )
        labels = [
            "All 67 covered systems",
            "3–15 pc",
            "15–30 pc",
            "3–30 pc",
            "Angular scale < 0.5 arcmin",
        ]
        keys = ["all_formal", "rh_3_15", "rh_15_30", "rh_3_30", "theta_below_0p5"]
        ax = fig.add_axes([0.35, 0.39, 0.53, 0.29])
        for i, k in enumerate(keys):
            row = reg[k]
            size = int(row["N"])
            for endpoint, color, off in (
                ("spatial", ruler, 0.10),
                ("joint", brick, -0.10),
            ):
                val = int(row[endpoint]) / size
                lo, hi = float(row[endpoint + "_lo"]), float(row[endpoint + "_hi"])
                ax.errorbar(
                    val,
                    -i + off,
                    xerr=[[val - lo], [hi - val]],
                    fmt="o",
                    ms=4,
                    color=color,
                    label=(
                        {"spatial": "Position", "joint": "Position and distance"}[
                            endpoint
                        ]
                        if i == 0
                        else ""
                    ),
                )
        ax.set(
            yticks=-np.arange(5),
            yticklabels=labels,
            xlim=(0, 1.03),
            xlabel="Recovery fraction (95% exact binomial intervals)",
        )
        ax.legend(frameon=False, fontsize=8, loc="lower right")
        paragraph(
            fig,
            0.32,
            "Compact sensitivity",
            "The 3–15 pc stratum yields 5/17 spatial and 3/17 joint recoveries. The 15–30 pc stratum yields 11/13 and 9/13. Population, foreground, distances and survey response vary across the benchmark. In the separate paired native 10-to-3 pc test, correct-distance CMD members fell from 384 to 176 for similarly exposed input stars. Source detection and classification are therefore an empirical compact-source loss channel.",
        )
        finish(fig)

        fig = section(
            "Observed luminosities and selection",
            "Measured losses in the accepted CCD experiments and the follow-up requirement",
        )
        st = sel["stage_counts"]
        chain = "  →  ".join(
            f"{st[k]['detected']}/{st[k]['N']} {t}"
            for k, t in (
                ("spatial", "blind position"),
                ("C_fit", "local fit"),
                ("numerical", "numeric support"),
                ("two_background", "dual background"),
                ("available_postselection", "available postselection"),
            )
        )
        y = paragraph(
            fig,
            0.844,
            "Native-pixel replay",
            f"{sel['local_replays']} of 144 saved trials have local replay records. "
            + chain
            + ". The 48 stellar populations are shared across three fixed South PS1 backgrounds at 100 kpc. "
            f"The replays include {sel['injected_nonmatching_C_modes']} fitted mode away from the injected sources. No discovery group crossed the threshold in the {len(sel['blank'])} matched blank runs. "
            "The accompanying table records availability and exact fixed-background intervals; crossed resampling uses shared population IDs. The number of backgrounds limits extrapolation.",
        )
        a = fig.add_axes([0.13, 0.36, 0.34, 0.25])
        ms = [
            numeric(r, "new_MV_interval")
            for r in distinct
            if r["unit_contains_literature_compatible_mode"] == "False"
            and r["common_automatic_selection"].startswith("passes")
        ]
        mags = [x[1] for x in ms if x is not None]
        a.hist(mags, bins=10, color=ruler)
        a.set(
            xlabel="Conditional system M_V (mag)",
            ylabel="Counting units",
            title="Observed eligible luminosities",
        )
        a = fig.add_axes([0.57, 0.36, 0.31, 0.25])
        if len(vectors):
            x = (bins[:-1] + bins[1:]) / 2
            a.step(x, np.median(vectors, axis=0), where="mid", c=ruler)
            a.fill_between(
                x,
                *np.percentile(vectors, [16, 84], axis=0),
                step="mid",
                alpha=0.23,
                color=ruler,
            )
        a.set(
            xlabel="Dereddened member g (mag)",
            ylabel="Fraction per 0.5 mag",
            title="Conditional member magnitudes",
        )
        paragraph(
            fig,
            0.29,
            "Scientific scope and next measurement",
            "The useful next data for unclassified compact systems are independent imaging that resolves blends and reaches the predicted turnoff and fainter main sequence. Stellar spectroscopy is useful where multiple clean, bright members are accessible. A broader selection experiment needs more depths, distances, luminosities, small radii, skies and verified host or human selection probabilities before an intrinsic luminosity function is identifiable.",
        )
        fig.text(
            0.09, 0.115, "Methods and benchmarks", size=10, weight="bold", color=ruler
        )
        fig.text(
            0.09,
            0.094,
            "Bechtol et al. (2015), arXiv:1503.02584; Drlica-Wagner et al. (2020), arXiv:1912.03302\nTan et al., arXiv:2509.12313v2 and arXiv:2510.11684v2; Pace, arXiv:2411.07424\nCerny et al., arXiv:2602.17652",
            fontsize=8,
            linespacing=1.5,
            va="top",
        )
        finish(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("work", "out", "known"):
        p.add_argument(name, type=Path)
    report(**vars(p.parse_args()))
