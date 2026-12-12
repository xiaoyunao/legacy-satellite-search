# Reviewed DR11 concentrations and their physical measurements

The author catalog contains 136 previously unpublished photometric concentrations. Rechecking all pairs of the 139 earlier groups at their revised centers with native DR11 member IDs produced no additional qualifying duplicate link. Draco III, Muñoz 1 and UNIONS 2 have published identities. The permanent DR11 identifiers were assigned to the other groups in order of right ascension.

| Candidate evidence | Positions |
|---|---:|
| Supported as photometric paper candidates | 79 |
| Specific additional data needed | 55 |
| Local host population accounts for the signal | 2 |
| Total reviewed unpublished positions | 136 |

The original visual assessments are retained. Photometric support describes localized resolved stars with compatible native colors after foreground, image and local field checks. The purity of this selected sample and its dynamical composition are open questions. The frozen joint-gr search covers 26,886.647579 square degrees. Broader distance estimates in the characterization come from fitting alternatives at the same positions.

## What changed the measurements

The saved PARSEC sequences now preserve the original initial-mass and integrated-IMF handoff at the RGB tip and ZAHB. The former phase-only interpolation included artificial points 0.24–0.31 mag from the native locus in the three representative fields. Removing them changed native core counts for 40 of the 136 candidates. In the foreground-cleaned sample one object acquired a positive area-scaled stellar excess. Overall, 115 pass the native residual checks compared with 114 previously. The spatial/CMD likelihood used the original SSP rows throughout. The revised evidence is bound to file and code hashes. [Count audit](locus_count_audit.json)

All 136 positions have native g and r image/model checks at the leading contributors. Three lie near cataloged SGA galaxy isophotes. In one such field seven suspect core fragments were removed. The remainder exceeds the matched background, and extended-source contrast is still problematic. Three fields project onto Sagittarius. Two cores agree with matched same-elliptical-radius comparison apertures; the third retains a distinct-color excess and a prominent common Sagittarius population. Its supported status calls for further physical confirmation. The code compares positions and areas on the actual WCS support. It records empty control sets when disjoint apertures cannot fit. The NGC 288, Sculptor and Fornax stress tests use off-core bins for the local elliptical host fit. High native evidence scores in such regions alone cannot establish a distinct group. DELVE 4 and DELVE 5 have 13 versus 1.0 and 35 versus 10.0 selected stars, respectively, against matched local medians. [Control measurements](host_control_test.json)

## Size and luminosity

In DELVE 5 the published-center, published-distance fit gives a posterior median radius of 14.0 pc. Freeing the center gives 15.4 pc. Using the outer background gives 17.0 pc. The published value is about 4.7 pc. At radii above 2 arcmin the saved native probabilities sum to 14.4, of which 13.9 lie on the published-distance color sequence. In the 2–6 arcmin annulus, 53 stars pass compared to 46.6 expected from the field. The colors alone offer little leverage to distinguish a sparse outer population from the field. For DELVE 4 the corresponding fitted radii are 6.0, 6.6 and 7.3 pc against a published 4.8 pc.

With injected radii of 3, 10 and 30 pc at 100 kpc, the 39 spatially recovered instances give median fitted radii of 6.6, 12.0 and 27.8 pc at the true distance. Conditional 68% intervals cover the true radius in 1/5, 15/22 and 11/12. Free-distance coverage is 0/5, 14/22 and 11/12. The 0.035 arcmin radius floor admits all these truth values. Extending parameter support does not remove the bias of the most compact recovered systems. [Truth comparisons](recovered_injection_structures.csv)

Eight reviewed objects lie at a structural grid edge. Their catalog rows carry a conditional radius bound. For 50 of the 79 supported objects, the dominance and numerical sampling of the distance mode and agreement of the independent radius/light fits support a conditional observed luminosity distribution. Their joint posterior medians range from 14.3 to 156.2 kpc, 2.6 to 62.4 pc, and −3.20 to +2.49 mag in V. These are ranges of estimates; absolute size and total light retain astrophysical systematics. Each selected object's light posterior contributes unit weight. The distribution has no survey-wide completeness correction. [Aggregate measurements](summary.json)

## Selection and known-system recovery

At 100 kpc and target V proxy −3, blind spatial recovery is 5/24, 22/24 and 12/24 at 3, 10 and 30 pc. The frozen automatic endpoint gives 2/24, 14/24 and 12/24. All three −1.5 cells give 0/24 at both endpoints. The sampled populations are crossed with three backgrounds. A zero in every resample cannot estimate the upper uncertainty in an unsampled population. Input IMF luminosity differs across the radius cells, and the 30 pc stamps omit 445/3,050 otherwise renderable stars. Experiments using the same input stars are identified separately in the paired-radius archive. At 20 ≤ g < 22, 48/117, 193/201 and 168/171 exposed stars were recovered as point sources. [Recovery figure](measured_selection.pdf) · [Exposure to point-source retention](point_source_retention.pdf)

The versioned common eligibility rule gives 88 known systems, with 54 spatial recoveries and 44 spatial-plus-distance recoveries. The complete reference roster contains 313 entries. The paper can use the known-system results to validate the method; the data address photometric recovery and characterization. Independent confirmation, intrinsic population abundance and a dark-matter inference require additional evidence. [Eligible known systems](known_recovery.csv)

The confidential author delivery pairs one 136-row master CSV with a 136-page dual-scale atlas, numeric figures, scientific definitions and reproducible private archive paths. Every page has a matching bookmark, ID and two images verified against the rendered source. GitHub carries the method and aggregate results. [Discovery methodology](https://arxiv.org/abs/1503.02584) · [DELVE discovery evidence](https://arxiv.org/abs/2510.11684) · [Selection-function calibration](https://arxiv.org/abs/1912.03302)
