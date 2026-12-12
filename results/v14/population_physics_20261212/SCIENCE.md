# DR11 fixed population · 12 December 2026

The [discovery release](../science_v1_20261209/baseline/manifest.json) and human assessments remain closed. The [prior measurements](../physical_results_20261212/SCIENCE.md) supply all 136 positions. The exact paper view still has 110 photometric concentrations, including 22 with tighter parameter constraints and 42 with an angular compact-response warning. All 24 unresolved positions and two environmental or imaging explanations are retained in the parent. No additional position, injection or human decision was introduced.

## Observed counts

Across 46,272 joint draws in 241 basins, including membership and stochastic light, expected contributions are as follows. Parentheses give pointwise 16th–84th percentiles from 8,192 realizations conditional on these objects. They exclude catalog sampling and class uncertainty.

| Parameter range | Adopted mixture | Principal basin | Retained native |
|---|---:|---:|---:|
| [Tan et al.](https://arxiv.org/abs/2509.12313) physical window | 31.781 (28–35) | 32.917 | 31.631 |
| Bright compact | 23.092 (20–27) | 23.047 | 22.857 |
| Fainter | 51.295 (48–55) | 50.469 | 51.687 |
| Other valid | 3.826 (3–5) | 3.562 | 3.819 |
| No light | 0.004795 | 0.005208 | 0.004795 |

The first three rows require Galactocentric distances of 10–300 kpc. The first two use −20 ≤ M_V ≤ 0 and projected half-light radii of 15–3000 pc and below 15 pc respectively. The third uses M_V > 0. [Feature weights](features.csv) show 10.24 of 11.09 equivalents between −2.5 and −2 mag at heliocentric D>60 kpc, and 10.33 of 10.48 between +1.5 and +2 at D<35 kpc. Both features remain with principal basins. The detection process and stochastic stellar membership enter these distributions.

Of 286 [literature](https://github.com/apace7/local_volume_database/tree/ecd7ee951b906c0613062fff066dae550cae0bf8) centers, 125 are covered by actual qualified DR11 polygons. 81 meet the common physical window and 74 satisfy both requirements. These comprise 52 confirmed galaxies, 14 ambiguous entries and eight clusters. The Tan galaxy list would include ten additional ambiguous entries. Only 41 of the 52 meet the discovery modulus constraint. All 110 candidate centers are covered. The independent named recovery denominator remains 54/88 positional and 44/88 position plus distance.

At M_V thresholds −4, −2 and 0 the confirmed cumulative baseline is 32, 48 and 52. Assigning every eligible candidate draw to the galaxy class gives 34.03, 70.07 and 83.78. This envelope changes class assumptions on a common geometric footprint. [DES selection](https://arxiv.org/abs/1912.03302) and Tan's population fit require modeled detection and spatial distributions. Neither DR11 benchmark fraction nor three-site injection efficiency can supply an all-sky correction.

## Stellar support and compact response

At fixed catalog positions and joint distances, use the ICRS center (266.4051°, −28.936175°), solar radius 8.2 kpc and zero solar height. Integrate the [McMillan](https://arxiv.org/abs/1608.00971) stellar, gas and bulge density over spherical shells, adding the NFW halo analytically. The current circular radial tidal coefficient is T=G(3M_MW/R³−4πρ_MW). With Plummer projected radius a, spatial half-mass radius h=1.30477a and living mass M, the enclosed-force ratio is Q=GM/(2h³T). The extended root L=sqrt((GM/T)^(2/3)−a²) exists only for a positive radicand.

- Q exceeds one in 78.92 object equivalents. This becomes 77.87–79.97 for ±10% Galactic halo normalization. 13.75 equivalents have no positive extended root. Only 0.42 of these carry the compact flag. Principal to adopted mixture changes the support above equality by 2.56 equivalents in absolute probability differences, with three majority switches. See [force](force.csv), [mode sensitivity](distance_sensitivity.csv) and [subsets](diagnostics.csv).
- Original stochastic draws reproduce all nine archived quantities. Observed plus unseen model stars give N. The reference relaxation time is 0.138 N sqrt(h³/GM)/ln(0.11N). It is shorter than the assumed 10 or 12 Gyr age for 97.98 equivalents. 13.36 have N below 100. Invalid logarithms are left undefined. The global isotropic stellar prediction sqrt(πGM/32a) spans 0.044–0.242 km/s across adopted medians. Remnant mass, tides at pericenter, local host forces and internal kinematics remain unconstrained. A low Q alone neither proves disruption nor measures dark matter.
- Matched 10→3 pc PSF and CMD ratios are 719/1709 and 176/384. Among five detected 3 pc placements, median inferred radius is 6.64 pc. The fixed-mass density ratio is 0.092. This geometric statistic cannot correct all candidates. The −1.5 proxy had 0/24 per size. [Efficiency](efficiency.csv) now bounds success in any of three fixed sites at 0.3123 (one-sided 95% for 0/8 independent populations). The historical automatic endpoint remains separate from author inclusion.

## Reproduction and delivery

The [receipt](delivery.json) records versions, checksum and QA. [Slurm costs](cost.csv) cover pilot and production. One shared CPU per step with one BLAS thread, 230 allocation seconds, 109.683 CPU seconds, peak 1,611,348 KiB, 0.000657552 billed node hours by allocation TRES. Local final runs for population, plotting and PDF assembly used 2.75, 4.57 and 5.18 wall seconds respectively, peak 467,763,200 bytes. Development checks and file transfers are outside those local timings.

Use the private physical archive and existing cached NERSC fit states. Set PYTHONPATH=src:. and call python -m scripts.v24_population TMP stage locally. Place points.csv in the private population_20261212 directory next to the closeout and physical runs. Under an allocated shared CPU in the archived verification checkout run python -m scripts.v24_replay RUN pilot and then the same module with RUN all. The replay consumes only stored fit states, registered masks and selected coordinates. Copy derived/, coverage.csv, mask.json and the core display caches for 002 and 007 from the closeout atlas and 115 from the physical panels to TMP.

Run modules v24_population, v24_figures and v24_appendix in that order with TMP as the argument, using the author package's captions and notes. Tectonic uses cached AASTeX 6.3.1. Render all twelve pages with pdftoppm -scale-to 680 -png to TMP/book. The release check requires the Slurm accounting extract and timing logs, compares the parent archive, exact candidates, probabilities, fonts, image dimensions, page IDs and CRCs, and refuses to replace a sealed ZIP. One private handoff contains seven figures, continued Table A1, scientific CSV, source arrays, methods and code. Only aggregate statistics and reproducibility metadata are public.
