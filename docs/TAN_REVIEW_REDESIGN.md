# Tan Figure 4 candidate-review redesign

This document records the archived v14-final-3 presentation and its measured screening evidence. For the active numbered review and plotting instructions, see [the current review guide](FINAL_REVIEW_GUIDE.md).

The scientific question is whether each saved DR11 response warrants independent follow-up once the compiled photometry, spatial signal, exposures and processing context are inspected together. The formal A search and its thresholds, distance and scale grid, production associations, and C fits are frozen. The screen operates on 163 already-drawn review units containing 765 saved views.

## What went wrong with the six-panel diagnostic

The old code expanded its main view to as much as ±1° and its positions to 3.5 fitted half-light radii. A 22.4′ mode put every selected star within 33.6′ into the red CMD layer. Its right-hand blue layer drew every CMD-selected point, irrespective of the C fit. The previous review PDF therefore made these fields look nearly solid. The new centre CMD is fixed at about 4′ radius, about 70 times less geometric area for that case. The position frame is fixed at ±0.15°.

The old density divided convolved counts by convolved usable area, with a 50% support requirement. When the production selection drops sharply, this local division and the old high-contrast grayscale still show a sharp edge and can amplify structure close to the mask. For a measured wide fit, a pair of equal geometric strips across the strongest 2′-smoothed support gradient gives:

| Quantity | Low production-support side | High production-support side |
| --- | ---: | ---: |
| Native g/r plus production mask-bit coverage, before search geometry | 98.4% | 98.4% |
| Production usable area | 0.0% | 87.7% |
| Raw PSF catalogue counts before photometric/production cuts | 3,321 | 3,024 |
| Usable PSF / CMD PSF / non-PSF counts | 0 / 0 / 0 | 397 / 241 / 588 |

The local support gradient peaks at 0.193 per arcmin. The original panel shows the boundary in both PSF and non-PSF density. An independent read of the Tan census pixels gave 0.0% and 88.1% good DES-assigned area in the same strips, nearly identical to the clipped production mask. The low-support strip is 98.9% DES-assigned but every sample has a census bad flag. This identifies the census quality restriction as the source of the production-mask step in this field. The same 22.4′ mode has C TS 2792, yet the usable CMD-selected density ratio in the fixed centre relative to the annulus is only 1.027. Its wider test also gives no central CMD excess. This case motivates the local and wider matched-aperture checks for broad C modes.

## What the four panels show

The geometry, sans-serif annotations, grayscale, distance-to-centre blue bar, maroon dashed PARSEC locus and probability coloring follow [Tan et al. (2026), Figure 4 on PDF page 12](https://arxiv.org/pdf/2509.12313v2#page=12). Positive RA offsets increase to the right. Both sky axes use local east/north Lambert equal-area coordinates, so the density denominator is in square arcminutes even at high declination. The geometry uses a 0.25′ grid and a 2′ Gaussian kernel. The displayed map requires a valid central pixel and at least 80% convolved support in the intersection of native g/r/mask and archived production support. Gray-blue pixels show unavailable or insufficient area.

The CMD uses dereddened DR11 g/r and the exact saved template shifted to the fit distance, with 16 to 24.5 mag display limits. For each probability panel the plotted values come from one saved C model and are joined by (RELEASE, BRICKID, OBJID). Reconstructed local count, summed probability and likelihood must satisfy the existing membership integrity check. The positions use the saved fit's local source domain within ±0.15°. The probability CMD uses the same central angular aperture as the blue CMD. In crowded scenes the display takes a reproducible subset of low-weight points and keeps every in-frame source with probability at least 0.05. Low plotted probability means a measured C value. Sources outside that fit's domain have no plotted membership probability. The formal photometric selection is the original scan's selection.

Subarcminute systems are broadened in the left panel by the common 2′ display kernel. Their unsmoothed C position panel keeps the actual angular separations.

Each measurement records the preserved scan and C context hashes, membership archive hash, catalogue array and selected-ID hashes, native and production mask hashes, and the resulting PNG hash. Density peak contrast after display normalization is descriptive. Aperture contrasts diagnose catalogue structure conditional on the selected, already-detected mode and do not calibrate a search significance.

## Real-data controls

| System or case | Core CMD density / annulus density | Extended-source CMD density ratio | Saved C TS after removing three strongest sources | Interpretation |
| --- | ---: | ---: | ---: | --- |
| Hercules | 2.38 | 1.28 | 63.76 | Recovered spatial and CMD structure with exact membership |
| DELVE 4 | 3.52 | 1.45 | 9.16 | Weak-system control retained |
| DELVE 5 | 3.97 | 1.14 | 28.43 | Weak-system control retained |
| P001 | 4.00 | 2.07 | 63.16 | Native image shows extended galaxy light and catalogue fragments. All three leading contributors bear the large-galaxy bit |
| P007 | 5.21 | 1.45 | 80.03 | Compact stellar response with recorded Ursa Minor environment. Its physical association remains open |
| Unclassified L0 | 3.11 | 0.80 | 3.38 | Spatial CMD evidence merits review despite weaker removal stability |
| Wide boundary example | 1.03 | 1.10 | 2776.76 | Production-mask edge with no convincing local or wider CMD concentration |

The above pilot used NERSC step 61773263.2 and checked the saved probability values against the C fits. The final pilot PDF has seven data pages and a cover. All eight pages passed structural/pixel, standalone-archive and independent render checks and were inspected against the source figure. The support contrast is measured from the frozen photometry and mask. The P001 image evidence is from the exact previously inspected native cutouts.

## Triage and blind audit

Rules were fixed after the pilot. A direct native-image diagnosis tied to the exact archived fit can flag an artefact. Strong coincident mask/extended-source evidence can also flag a fit. Nearby known stellar structure is recorded as an environment. Weak or broad ambiguous responses remain uncertain. For broad fits the screen requires CMD support within either the diagnostic core or the wider aperture before treating C alone as promising. Small angular radius, low C TS or few selected stars never suffice for an artefact label.

The phase-one sample contains all plausible units and both weak controls, plus a simple random sample without replacement within each lower-priority stratum. Strata use region group, regional score band, machine outcome and dominant evidence type. At least one and at least 25% of each nonempty stratum are drawn, rounded up, with conditional probability equal to the draw size divided by the stratum size. The per-unit original probability and this second-stage conditional probability remain in the held ledger. This audit estimates review outcomes within its explicit multistage design. Physical-system completeness still requires separate calibration.

Similar views share a page when fitted centre, distance, size and high-probability source overlap agree. All underlying modes and the omitted alternative links stay in the held ledger. The delivered order and aliases are randomized independently of the audit draw. Phase one omits source identities, absolute position, discovery scores, cutouts with identifiable environments and the machine indicators. The later response seal binds the exact release hash.

Full-book layout inspection identified long runs of similar fits within individual units. The first 120 evidence pages now present one representative per unit. The exact archived fragment mode leads its control case. Elsewhere the representative favors a supported mode with stable C and local CMD contrast. Remaining retained views follow in an indexed appendix. This presentation step preserves the draw, probabilities and earlier triage, and keeps one response row per unit.

The qualified DR11 footprint and the previously measured LS–PS1/DES/DELVE comparisons remain applicable at their published scope. A candidate-marked Aitoff map follows the user's completed assessments and uses the `follow_up` subset.

## Reproduce from the frozen NERSC inputs

Use an allocated Slurm CPU node and the project's Python environment with the review dependencies. The private comparison needs the archived original assembly, source fits and field cache. Set the approved `LS_DR11_ROOT` and `LS_SAT_DATA` paths and run from the matching project revision.

```bash
export PYTHONPATH=src:. MPLBACKEND=Agg OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
review_root="$LS_SAT_DATA/runs/v14/human_review/final_private/tan_v3"
.venv/bin/python -m scripts.v14_tan_review all "$review_root" --workers 15
.venv/bin/python -m scripts.v14_tan_screen "$review_root"
.venv/bin/python -m scripts.v14_tan_presentation "$review_root"
.venv/bin/python -m scripts.v14_stage1_pdf --input "$review_root/presentation/anonymous_plan.json" --output "$review_root/phase1_primary"
.venv/bin/python -m scripts.v14_stage1_verify --plan "$review_root/presentation/anonymous_plan.json" --package "$review_root/phase1_primary"
```

The registered pilot guard binds the bulk render implementation and screen code. Review passes are source-bound. The assembly creates one held presentation crosswalk in a fresh directory. Reuse it to rebuild the same PDF if required. Archive the held crosswalk separately and independently render every anonymous page before finalizing the package.
