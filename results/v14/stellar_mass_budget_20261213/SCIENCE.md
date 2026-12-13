# Stellar remnants and the local Galactic force • 2026-12-13

The [population release](../population_physics_20261212/SCIENCE.md) is the observational input. The 136 parent dispositions, 110 included candidates, measurements, multimodal distances and human assessments are unchanged. This calculation tests the stellar mass inside a **fixed deprojected half-light radius** h. It keeps the original living mass, velocities and relaxation reference. No additional search, grading or classification took place.

## How much of the circular requirement can an evolved population meet?

At each of 46,272 joint draws the required mass inside h is T h³/G. We compare this with half the living mass plus either half or all of the retained remnant mass. The table gives summed probabilities of reaching equality in the adopted mixture. Four draws with no light account for 0.004795 equivalent outside both outcomes.

| Retention | Spatial distribution | Meets circular requirement | Below requirement |
|---|---|---:|---:|
| Living stars alone | Plummer | 78.9224 | 31.0728 |
| WDs | Same as light | 83.4366 | 26.5586 |
| WDs | All within h | 86.3447 | 23.6505 |
| WDs, NSs, stellar BHs | Same as light | 83.6195 | 26.3757 |
| WDs, NSs, stellar BHs | All within h | 86.6041 | 23.3912 |

The most generous canonical scenario closes 24.7% of the original below-equality weight. With the assumed high-mass tail, moving WDs inward matters more than retaining every NS and BH. The [other distance weights](population.csv) give 85.96–87.10 in the full-enclosure scenario. These units describe support across the fixed catalog, with no population completeness correction.

The nine preselected low-Q cases all retain positive median shortfalls under each tested force reference. Even with all remnants inside h, their largest circular support is 0.0652 rounded upward. The maximum becomes 0.310 for the spherical nonrotating tide and 0.350 for the axisymmetric nonrotating tide. The two controls have high circular support under adopted distances, though a retained near alternative strongly changes one result. These requirements cannot establish a dark halo, an orbit or a disruption time. Preferential low-mass escape could increase retained mass per unit light, but testing that mechanism requires an independent initial normalization and dynamical history.

## Numerical convention and checks

- Replayed all nine photometric quantities and all selected templates, counts and photometric retentions. Normalization uses the actual clipped gradient weights of PARSEC int_IMF. An independent Poisson population above the last living template mass follows the same [Chabrier 2001 IMF2](https://arxiv.org/abs/astro-ph/0107018) continued to 100 solar masses. Extrapolating that lognormal tail is an explicit modeling choice.
- Checked the low-Z prescriptions against [SPISEA IFMR_Spera15](https://github.com/astropy/SPISEA/blob/8c0da04e6797173bb77b5e99e74b0ac8fce0b0b9/spisea/ifmr.py), with the [Kalirai extrapolation](https://doi.org/10.3847/1538-4357/aca09d) below 7 and [Spera et al.](https://arxiv.org/abs/1505.05201) above. The implementation classifies 1.27 solar mass remnants as WDs. Model returned mass is 35.5–36.2%. Small signed differences in seven living draws are consistent with tabular precision.
- Eight continuous-mass realizations per row share retention and concentration comparisons. The eleven-case seed repeat changes any quoted support by at most 0.00912. This test does not include stellar evolution or Galactic model systematics.
- For 3,648 rows in the eleven cases, remove the circular term first and then evaluate the full three-dimensional [McMillan17 force](https://github.com/jobovy/galpy/blob/47f049f392c54b0df0efb8b5873a5503a6ebae21/galpy/potential/McMillan17.py) Jacobian. All largest eigenvalues are positive. Kepler scaling, frozen radii, Poisson trace and step-size checks pass. See [diagnostics and package hash](delivery.json) and [shared accounting](cost.csv).
- Reproduction uses scripts/v25_replay.py on an allocated CPU, then v25_tensor, v25_budget (pilot and all), v25_summary, v25_plates and v25_release locally. The private handoff includes normalized inputs, the full model matrix and case evidence, 110 CSV rows with all 186 original fields plus 14 summaries, eight figures and five unchanged appendix sheets. No source-level output is published here.
