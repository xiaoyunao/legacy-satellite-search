# Work log

## 2026-12-13 · Verify manuscript artwork at delivery

- Compared the desktop discussion package with the private originals. All seven pages used different renders, especially the population and environment panels. The plate revision had preserved the canonical paper figures.
- Ran py_compile, paper26, assemble26 --paper-only and publish26. PDF rasters and PNG pixels reproduced the frozen originals. Verified desktop PDFs, preview, ZIP, author transfer files and remote Git tree. No changes to the science tables or meeting plates.
- Manuscript source was unavailable locally. Use the ordered vector PDFs and their checksums at typesetting.

## 2026-12-13 · Restore the pilot plate layout

- The desktop discussion package had independently rendered panels. Comparing only the earlier private repository missed the mismatch.
- Updated private plates26, assemble26 and publish26. Ran py_compile, plates26, assemble26 --plates-only, publish26 and pdftoppm. Restored original panel sizes and linear radial axes, keeping a separate colorbar margin.
- Matched every compiled page to its standalone rendering and compared the desktop ZIP with the extracted files. Verified the remote private Git tree and retrieved a sample through the connector. Original ZIP backed up privately. No measurement or paper-figure changes.
- Use the updated desktop PDFs for discussion. No compute outstanding.

## 2026-12-13 · Private author figures

- Kept science at 45652b0. Private renderer and display extracts live in the author repository. Public changes only update project logs.
- Ran py_compile, shared extraction, local plates26, paper26, assemble26 and audit26. The first pilot used pixel centers. Restoring the original aperture subpixel rule reproduced on/off areas. Shared jobs 63101143, 63101167 and 63101209 used about 0.000187 CPU node-hours including the failed pilot.
- Checked all pages, font embedding, plot boundaries, membership hashes, oriented coadds, table and overlap. Fixed outer colorbar clipping and backend layout drift. Fresh private git fetch and publish26 check verified all 173 files. No pending compute or review.
- Next use the private index for author discussion. No changes to the search, labels, measurements or paper.

## 2026-12-13 · Sealed stellar mass budget

- Ran scripts.v25_release after code commit b533238. The 203-entry private ZIP passed CRC and per-file hashes. All 13 pages rendered and all 110 appendix entries matched. Shared use 0.000429687 node hours.
- Updated aggregate SCIENCE.md, delivery and release pointers. Further interpretation depends on remnant production, the low-mass escape history and distance ambiguity. No additional review is requested.

## 2026-12-13 · Conditional remnant masses and local tides

- Added scripts/v25_{replay,tensor,budget,summary,plates,release}.py. Parameterized the earlier plot legend and appendix offset with original defaults.
- Ran shared CPU replay 63098014 and 63098080, then py_compile, tensor, two pilot seeds, full budget, summary, plates, pdftoppm and release check locally. The 46,272 living rows and 186 prior columns agree. Verified individual template increments, returned mass and the low-Z SPISEA branch.
- Circular support rises from 78.92 to 86.60 equivalents at full enclosure. The nine low-Q cases still have median deficits. The frame changes requirements more than flattening. Lifetime and galaxy class remain unknown.
- Both jobs completed. Maximum support difference across pilot seeds 0.00912. All 13 pages and five reused appendix sheets checked. Next seal and verify the private package and publish aggregate results only.

## 2026-12-12 · 固定样本的光度、恒星自引力与潮汐

- Sealed 73-file private archive with scripts.v24_release after py_compile and PDF/CSV/ZIP QA. Input and unchanged parent hashes verified. Local rerun produced identical science CSV. Published aggregate results and updated main pointers. Total shared charge 0.000657552 node hours. No pending fits or assessments. Next use the conditional results for author interpretation.

## 2026-12-12 · Joint population and force calculations

- Goal: test how much of the fixed sample can enter the galaxy census window and whether living stars can supply the present circular half-mass force. No catalog edits, new survey, review or injections.
- Added scripts/v24_{replay,gravity,population,figures,appendix,release}.py. Ran shared CPU replay (63080339, 63080399), qualified polygon queries, local py_compile, gravity checks, population, figures, Tectonic, Poppler and release.check.
- 46,272 rows reproduced in all nine archived values. Matched 110 selected centers and 52 confirmed galaxies in the common window. Enclosed-force support 78.92 equivalents. Zero-event correction uses eight independent populations per size.
- Default AASTeX 6.3.1 resolves missing 12-pt cache. Attach the output page to the PDF writer before merging. Checked all seven figures, 110 IDs and five continuation sheets. Next seal one private ZIP and publish aggregates. Conditional stellar model only.

## 2026-12-12 · Seal physical results

- Code d9ec0c2. Ran v23_archive verify/pack and ZIP CRC plus SHA256 validation of 868 packaged entries. Private author delivery physical_results_20261212 contains one CSV, 172-page atlas, inclusion view, five PDF/PNG groups and plotted arrays. A reduced ZIP carries the same table, notes and appendix.
- Updated CURRENT_RESULT, README, PLAN, docs and the public SCIENCE and delivery records. The old archive and raw data remain unchanged. Total shared charge estimate 0.003053385 CPU node-hours. No failed jobs. The scientific endpoint is reached for these data. No further manual assessments requested.

## 2026-12-12 · Fixed-position measurements and compact response

- Tested whether the sequence survives removing foreground stars and whether the off-core field absorbs each local peak. Reused 1823858 and the checked private archive. No new searches, labels or injection runs.
- Updated v20_native (saved background), v22 catalog/author/plates/atlas/radial and scripts/v23_*. Four shared NERSC allocations recovered 136 sets of pre-exclusion weights, checked WCS orientation, re-rendered one object and matched CMD stages in 144 placements. Ran v23_modes, trials, catalog, atlas, physics, figures and archive verify locally.
- Found two changes from considering secondary modes. Counts are 110 supported, 24 unresolved, 2 environmental. Reproduced 31 near/far and 23 size ambiguities. Paired PSF ratio 0.421, CMD ratio 0.458.
- py_compile and unittest discover -s tests -q passed (75). v14_production redirected to temporary storage reproduced the record/manifest hashes. Historical funnel and eligibility summaries predate final input refresh, left untouched. All 310 hypotheses, 9,768 contributor rows and 172 atlas pages verified.
- Remaining work at this checkpoint is author notes, private packaging, checksums and release pointers. No author relabeling.

## 2026-12-12 · Audit the 136 fixed positions against the released decisions

- Verified ac44a57 against origin/main, the private archive SHA256 and the reconciliation map. Ran scripts.v22_audit via shared CPU. Replayed every decision from field values and saved the branch intersections in private prior.json. The 55 fallback rows split into 27 sparse comparisons, 9 low contrast, 11 native evidence, 7 morphology and 1 coverage. Of these, 32 have <4 controls and 13 have none. The two legacy on-counts differ for 111/136.
- Traced the C deletion test to ranking by decreasing fitted membership in review.py. Aperture depth had been conditioned on the presence of three stars. The two native/joint basins could also differ. Added v22 support, controls, states, host, image and geometry measurements. Kept the historical fitter's default grid intact.
- Pilot against coadd masks and depth maps. Fixed the special census code 0, checked cropped edge rows, corrected the provisional stress-field names against sky coordinates (47 Fornax, 48 Sculptor). Changed retired cache reads to primary Tractor bricks after sweep I/O stalled. Fixed the two-array luminosity return and reused the trial mask after the field cache was retired.
- Ran v22_production, bind, assemble, stress, radial, catalog, paper, pdf and seal in shared Slurm jobs. Matched IDs and masked areas, extended 38 grids, checked 310 hypotheses and 9,768 contributor records. No unassigned excluded pixels or coverage mismatches. 109 photometric recommendations, 24 unresolved, 3 explained. Physical subset 22. Search and labels unchanged.
- Ran v22_author locally, verified all 1,031 SHA256 entries, exact CSV subset, 136 bookmarks and 272 image round trips plus 36 appendix pages. Verified CFS manifest for 3,247 files. Cost including failures 0.09827 node h. Moved one historical panel origin into private comparison_origin.json for the public code. Verified the round trip to the executed values. Updated public results, README, project status and plan.
- py_compile and unittest discover for test_v22_closeout.py and test_v14_tan_diagnostic.py passed. No further review or compute queue. Authors decide inclusion. Shared backgrounds, ambiguous distances and unresolved central blends limit population inference.

## 2026-12-12 · Reconcile all reviewed positions and deliver the native photometric catalog

- Rechecked native member IDs at revised centers. Froze 136 RA-ordered unpublished positions after accounting for three published systems. The failed global score no longer controls catalog or figure export.
- Fixed the PARSEC RGB/HB counting locus and cache identities. Recomputed 221 object/control fields and 39 recovered injection fields. Foreground-cleaned checks now pass at 115 of 136 positions. Discovery and human labels remain frozen.
- Ran v21_process, v21_structure, v21_environment, v21_hosts, v21_audit, v21_finish and v21_seal on shared NERSC CPU resources. One PDF launch lacked pypdf; the validated PDF environment completed the identical task. Code, inputs, corrected measurements and component hashes are durably archived.
- Measured host and matched-sky alternatives for every candidate. Native evidence supports 79 photometric candidates. Fifty enter the conditional observed luminosity distribution; 55 require additional data and two are consistent with their host. True 3 pc sizes are inside the refined grid, but the median recovered radius is 6.6 pc at fixed distance (five cases).
- Verified all 136 PDF bookmarks, 272 embedded images, the author CSV, every ZIP member and 1,492 durable archive files. Ran py_compile, 68 repository tests and git diff --check. This round used 0.013223 billing-equivalent CPU node-hours across 20 allocations, including the failed PDF launch.
- Public results and provenance: results/v14/candidate_completion_20261212/. Next work is author interpretation and object-specific follow-up. Finite-purity and intrinsic-abundance calibration remain open.

## 2026-12-12 · Close the fixed worklist and test the publication criterion

- Completed 139 native position measurements, 82 control positions and 39 cached injection characterizations. All 139 have secure-foreground residual records. Saved per-source probabilities and joint physical states privately.
- Calibration on 33 fields, held-out test on 32. Neither weak positive clears the registered cutoff. Three of four extreme calibration scores occur close to published systems. A public new-object count remains undetermined.
- Generated the named recovery CSV, conditional selection measurements, literature comparison, qualified footprint and dual-scale weak-control PDF. Verified page size, ordering and embedded image bytes; inspected all eight rendered pages.
- Final shared-CPU accounting totals 0.08582 estimated billed node-hours. Verified 1,980 private files and freed 8.367 GB of reproducible scratch grids after checksum validation. The 12.49 MB author ZIP has a per-file SHA-256 manifest.
- Ran scripts.v20_decide, scripts.v20_evidence, scripts.v20_archive on shared CPUs and scripts.v20_package locally. See results/v14/fixed_catalog_20261212 for exact results, resource use and checksums. Next measurement is a host-matched field calibration on existing positions.

## 2026-12-12 · Validate the fixed-position inference on native catalogs

- Reconstructed all 221 native field windows for the fixed positions and controls. Bound member probabilities to native source IDs and retained full joint latent states, the native marginal, secure spectral exclusions and per-arm ancillary evidence.
- Tested two weak known controls on a halved and, where needed, quartered distance grid. Both have positive native evidence. Their fitted half-light radii exceed the literature values, particularly for DELVE 5. Keep the structural calibration limitation explicit.
- Compared synthetic SDSS-like g/r and Johnson V for 3,000 Gaia XP standards in six cells. Archived the queries, file hashes, and color-binned residuals. The check covers the bright calibrators.
- Rendered the approved wide and core six-panel diagnostics on both controls. Verified native source IDs and mask provenance. Replayed saved injected catalogs after converting archived string coordinates to degrees.
- Commands: shared Slurm runs of v20_joint_run, v20_image_replay and v20_atlas. Local Python syntax validation and 68 unittest cases. Next: close all per-position checkpoints, evaluate the registered rule against the withheld controls and package its measured outcome.

## 2026-12-12 · Reconcile published systems and the native compact experiment

- Read the revised fixed-catalog prompt and froze the native evidence/holdout rule before the pilot. Reused the discovery release and original assessments.
- Pinned the Local Volume Database snapshot and Smith et al. Table 5. The Draco III sightline matched 21/21 published Gaia IDs to selected native sources; four have archived peak membership above 0.2. The position offset is 1.08 arcmin.
- Recomputed named recovery from the accepted WCS polygons and blind peaks. The historical 67 still yield 40 at the published 0.25 mag distance tolerance. The named union yields 44/88 (54/88 position only), including 6/28 for 3 ≤ r_h < 15 pc.
- Joined the 144 production trials to native image stages. Spatial recovery is 39/144 and the saved automatic endpoint is 28/144. Crossed resampling of 48 latent populations and three backgrounds gives 95% intervals of 0.153–0.410 and 0.083–0.326, respectively. These intervals refer to the measured experiment.
- Commands: scripts.v20_literature on a shared allocation, scripts.v20_benchmark and scripts.v20_selection locally. Verified the cropped native-mask reconstruction against 1,937,664 accepted pixels and 15,585 selected rows. Continue with held-out native controls, posterior sampling and conditional figure release.

## 2026-12-11 · Validate the retained concentrations and compile the manuscript

- Bound 161 visual aliases to 139 source-verified concentrations and five validation fields. Ran v19 inventory, native and external fits, control measurements, injection loss replay and final-grid checks in shared allocations.
- Wrote and compiled the manuscript, checked all 46 PDF pages, reconciled all 243 labels, and validated the private ZIP and archive. Public deliverables are aggregate results, methods and checksums.
- Tests: 66 passed, 2 skipped. Charge estimate including failures 0.1083 CPU node-hours. Archived 5644 verified files, then reclaimed duplicate scratch products and relocated 106 closed project logs.
- Open science: matched external fields and deeper imaging for individual candidates, contamination estimates, and physical selection coverage beyond the three 100 kpc backgrounds.

## 2026-12-10 — Measure the reviewed DR11 sample and saved injection selection

- Ran `v18_objects` and `v18_restore_objects` on shared Perlmutter CPUs. All 163 retained rows, including the two controls, have common conditional measurements. Twelve rows required historical-cache restoration; compared original provenance, masks and cutflow. Five-object pilot and production quadrature checks passed.
- Bound the fixed photometric contributors to Gaia DR3 and DESI DR1 MWS and published compact-system spectroscopy. Corrected heterogeneous published FITS columns and used sky coordinates for the Gaia archive's HEALPix checks. PS1 and SDSS returned 112 and 92 usable science-position CMD measurements. Recomputed southern i/z at the adopted modes.
- Grouped 161 science rows into 139 statistical sky units. The two literature-compatible units are Muñoz 1 and UNIONS 2. After the common-criteria and literature flags, 57 statistical units remain for conditional follow-up. The named 67-object benchmark and the native-injection selection both have explicit denominators.
- Replayed all 144 accepted native trials and three matched blank controls. The missing pre-existing field caches were reconstructed from their registered inputs. 39 positional recoveries and 28 passing all available numerical, native-image and matched-background checks. All 11 upstream losses in the recovered subset arose at the common numerical stage.
- Verified the 407-row master and unchanged review PDF and selection hashes. Inspected all five pages of the single English science report and archived the executed scripts, per-object evidence and replay receipts on CFS. Repo tests passed (68 run, two skipped). Shared allocations used an estimated 0.06359 billed node-hours, including failed attempts and storage checks.
- Compared and cleared the sealed-release scratch stage and 51,260 duplicate old cutouts after verifying the durable archive. Removed the temporary replay field caches. Original source masks, native injection images, label history and previous PDFs remain in established archives.

## 2026-12-10 — Close manual assessment of the frozen DR11 catalogue

- Ran `scripts.v18_labels` against the original private manifest and CSV. Verified 48 new retains and 195 preserved judgments, 407 unchanged stable IDs, 243 completed assessments, zero pending, and 161 retained non-controls. Archived the exact chat statement in the private label snapshot on local disk and CFS.
- Published the label receipt and the named known-system denominators. The fixed 67-object benchmark reproduces 49 spatial and 40 joint recoveries.

## 2026-12-10 — Restore the approved review booklet for the sealed 48

- The final catalog assembler exposed four-panel profile PNGs in its HTML reader and skipped the approved PDF assembler. Bound the original N-supplement rendering path to the selected qualifying mode and membership of each sealed ID in `scripts/v17_review_pdf.py`.
- On Perlmutter, shared job 62956078 stopped on a missing field cache. Job 62956346 repacked three historical caches from the registered on-site DR11 sweep catalogs and WCS masks. Their input manifests and selection counts matched the original scans. Four pages used these caches. Temporary field arrays and panel PNGs were removed after PDF verification.
- Ran the approved `make_pdf` and `verify_pdf`, then `scripts/v17_verify.py`, SHA-256 checks and local Poppler rendering. All 48 headers, bookmarks, CSV rows and original membership bindings agreed. All 96 embedded six-panel images matched their rendered pixels. Inspected all pages and compared with the archived N supplement. The private files on local disk and project storage have matching hashes.
- Recorded both shared jobs in the resource ledger (0.017763 estimated billed node-hours). Public aggregate checks are in [presentation_qa.json](results/v14/catalog_final_20261210/presentation_qa.json). User-facing instructions point to the PDF and CSV.
- Added current assessment status and preservation counts to `v17_verify.ingest`. Validated the import path with a disposable fixture. The actual release still has 195 assessments and 48 blanks. Import the returned CSV by stable ID and close this release after verifying 243 assessments and zero eligible blanks.

## 2026-12-10 — Release the finite DR11 catalogue

- Sealed 10,356 discovery records including two native-coverage exclusions, 22,908 seeds, and 20,595 mode dispositions. The two new numerical passes carry their actual local and background outcomes.
- Shared job 62953116 checked 414 branch associations on original entry measurements. The exact 48 blank selected IDs match the previous set. All 48 have a historical mode outside the earlier binding/fallback scope, 40 also have recovered membership provenance. All 195 original grade/note/confidence triplets matched the original inputs. Two retained controls are identifiable.
- Job 62953440 independently rebuilt the reader navigation, checked 713 contributor ID occurrences and verified 1,138 native gr cutouts from the archive. Local `scripts/v17_verify.py` reproduced membership and validated every delivered hash. NERSC private CFS transfer checksums and the HOME pointer resolve the sealed manifest. 152 unchanged PNGs use APFS copy-on-write clones locally.
- Updated CURRENT_RESULT, PLAN, project memory, status, decisions and cumulative Slurm ledger. The three finalization allocations, including the initial legacy-card failure, used an estimated 0.00160 billed CPU node-hours. All 407 catalogue records and 19 boundary-limited new modes are retained. Human response and independent confirmation are outstanding.
- After grades arrive, import exactly the sealed ID set as a separate label snapshot. Compare the extra-band models and host alternatives on retained IDs.

## 2026-12-10 — Final catalogue admission and label integrity

- Implemented per-mode joint admission before representative selection in `scripts/v17_catalog.py` and a separate release/grade verifier in `scripts/v17_verify.py`. The original assessment, notes and confidence are checked against the three source files.
- Read `mode_status.csv`, seed and record indexes, native-WCS receipts and the archived 414 associations. Shared pilot 62952900 identified legacy colour cards without a template hash. Resolve the model from the hash-bound original scan manifest for those cards. Python parse and diff checks passed. Release awaits full artifact verification.

## 2026-12-10 — Link registered seeds to reviewed physical objects

- Read the 10 December handoff, fetched the frozen baseline and verified all 666 private archive checksums. Enumerated the exact nine nodes for each unattempted seed. Verified the five historical fitter hashes covering all 2,514 against Git blobs with `scripts/v16_lattice.py`.
- Implemented cache-only field-level fits and common candidate profiles in `scripts/v16_*.py`. Pilots 62945384 and 62945393 ran on CPU shared resources. The profile batch 62945411 reused ten previous fits and completed 57 additional dual-background profiles. Job 62945584 completed the finite 201-seed grid and the 67-object parameter/colour follow-up.

- Validated 2,313 unreachable seeds, measured all other 201, recovered 892 legacy membership hashes and tested 1,988 saved or new modes. Two centres lacked a valid native gr pixel after checking adjoining bricks. No discovery rerun.
- Reconciled 414 branches into 213 positions, one already represented. Preserved 195 assessments. Private master contains 407 positions, 152 primary figures and 218 characterized modes. The review anchor selects 48 new positions. Registry, source-cut and parameter definitions are in [the current result](CURRENT_RESULT.md).
- Checked Slurm parent and step accounting, original receipts, 409 HTML anchors and 152 PNGs. Private CFS archive verified 10,349 files including a bundle of 51,260 individually verified native stamps. HOME holds the master and pointers. Cost estimate 0.05797 billed node-hours out of 2.
- Corrected a missing branch input key after job 62945584 and an undefined rank correlation on a constant observable after 62945895. Checkpointed science completed before the reporting failures. Packaging job 62946474 ended COMPLETED with exit 0. The macOS transfer launcher restarted after successful verification; removed its launchd registration and verified its final local outputs again.
- Final checks: `PYTHONPATH=src:. .venv/bin/python -m unittest discover -s tests -q` ran 68 tests, two skipped, no failures. Local member-free reader and scientific tables occupy about 26 MiB after removing this run’s temporary inputs and duplicate profile figures.
- Next action is photometric assessment of the 48 new positions and targeted independent follow-up. Two centres remain unassessable in the available native gr data.

## 2026-12-09 — Evidence release verification

Rebuilt the 195-row intake from original bytes and checked rowwise equality. Confirmed all ten private PNGs, numerical interval ordering, member retrieval, tagged production hashes and local report links. Verified the 666-file private NERSC HOME archive, including spectra-model metadata, membership products, grids and stamps. Fourteen Slurm allocations have terminal accounting. The four pre-existing untracked density scripts were excluded.

## 2026-12-09 — Three reviewed cohorts and compact-system validation

Bound 195 grade rows to the three release receipts. Verified 81 real-sky tests, 10 two-background grids, 143 native pixel bindings, C fallback and three ranked missing-seed diagnostics. Replayed the host strategy on separate evaluation fields; DELVE 1 remained and Koposov 2 missed. Executed scripts/v15_* with Slurm CPU shared, including two corrected failures. Tagged discovery 260f222. Validation, resource ledger and output links are in the [science report](results/v14/science_v1_20261209/science_report.md). Next: prioritize independent imaging and separate the host alternative; keep 2,514 frozen unattempted seeds explicit.

## 2026-12-09 — Discovery baseline v1

Bound the 7,511 production scan manifests and 56 code/configuration combinations. Verified field termination, retry acceptance, exact C seed states and qualified WCS union on Perlmutter (62919308). The release manifest and cuts are in results/v14/science_v1_20261209/baseline. Subsequent candidate measurements have a separate version.

## 2026-12-09 — after the two human grade forms

- Sealed 162 grades and both template receipts. Joined 10,356 discoveries and 20,394 C modes. Ran the v14_post modules through CPU shared allocations. WCS replay reproduced both diagnostic fields exactly.
- All 83 retained units received native gr image checks and local likelihood profiles. Ten received real matched-sky comparisons. Six positions merit follow-up; 33 additional previously unseen units received anonymous pages. No independent discovery confirmation.
- Compiled the changed Python, checked both controls, the retained sample counts, all 33 bookmarks, the 66 embedded images, the local PDF rasterization and returned forms. Wrote the [scientific report](results/v14/post_review_20261209/science_report.md).
- The first launcher lacked execute access; the legacy member hash can be absent. Recorded both failed allocations. Cached bounded reads and resuming completed units reduced wasted runtime. Slurm estimated 0.02806 CPU node-hours including failed and cancelled jobs. Next: review only the N addendum and distinguish the remaining local/host alternatives.

## 2026-12-09 — compact science closure

- Read the authorized closure prompt, checked NERSC and the frozen source snapshot. Shared jobs 62907935, 62908012, 62908171, 62908205 and 62908287 ran the footprint, cache-based control diagnostics, compact replay and addendum work. First imports used a venv without Shapely. Verified the existing geometry environment on retry.
- Replayed 28 native-good residuals through the original masks. Six known systems show the scarcity or threshold limits in compact recovery. Kept production A after the negative two-miss replay.
- Joined 5,534 compact A records and exact C origins. Verified 42 added anonymous pages and blank forms. Original 120 pages preserved and the new private crosswalk archived. Charged CPU node-hours estimated from actual Slurm billing at 0.0261. Await grades for the two files in one review session.

## 2026-11-22 — dual-scale survey63 review release

- 61784291 ran the six real pilot cases and redrew the frozen current review sample. Compared actual pages to both v11 survey63 references. Decluttered the plotted member layer in dense cases while preserving the measured counts and likelihood.
- Verified 120 numbered main pages, 451 indexed alternate pages and 43 machine-screened pages. Job 61784819 corrected the supplement paper size before release. Every image and all rendered pages passed. Archived the numbered private source mapping with unchanged representative modes and audit probabilities.
- Removed 58 prior local display files after verifying v14-final-4. Needs one completed numbered table before the candidate map.

## 2026-11-22 — Tan-format single review verified

- 61773263.2 accepted the Figure 4 pilot and its pixel/coverage/count checks. Step .5 verified the census attribution of the boundary. The source image and mask reprojection preserved original fit membership.
- 61773263.3 measured 765 modes on 163 units. Step .8 ordered the final 572 pages with one main view for each of 120 units and indexed alternatives. Verified all C joins and plots. Measured outcomes, with the number shown in parentheses: Plausible / requires human review 88 (88 shown), Known-system environment 3 (3 shown), Clear image/catalogue artefact 2 (2 shown), Uncertain / insufficient evidence 70 (27 shown).
- Each phase-one page passed pixel, render and privacy tests. The private archive has 773 verified input/evidence items. Updated the single review pointer and retired 1704 approved old local display files.
- Pending: one human response seal followed by context and candidate-map release. No physical or population claims changed.

## 2026-11-22 — real-data Tan-format pilot

- Native thread tool retrieved the full newest redesign request. Rendered page 12 of arXiv:2509.12313v2 and compared Figure 4 with the exact six-panel implementation and real plots.
- Six-panel red and blue overcrowding follows the saved radius-dependent aperture and scatter code. One wide saved mode has production support of 0.00 and 0.88 across its strongest boundary, with native support 0.98 on both sides and 3321/3024 raw PSF sources in equal strips. This is measurable catalogue-support truncation. The model alone does not explain the local sky.
- Interactive step 61773263.0 stopped at an old relative image-manifest path. Resolved it relative to its own verified manifest. Step .1 completes ten exact-source views plus Hercules. P001's top three contributors are galaxy-marked, with strong extended-source contrast. DELVE 4 and 5 pass the local spatial CMD and C stability criteria. P007 retains its stellar-environment evidence.
- Added a fixed Tan layout and a WCS-based area/candidate screen on the unchanged baseline archive. Checked the equal-area map round trip across RA wrap and high declination, and an exact mask-normalization fixture. Final plotting/triage repeat and batch acceptance follow the pilot.
- Step 61773263.3 completed 765 exact-source measurements and the first full page arrangement. The screen identified 88 plausible, 3 known-environment, 2 clear-artefact and 70 uncertain units. Its immutable blind draw includes 120 units. Thumbnail inspection exposed long runs of alternatives for a few units. The presentation pass puts one representative per unit first and places all other retained views in an indexed appendix. A new ordering pilot reproduced exact raster pixels and appendix indices. No change to the draw or screen thresholds.

## 2026-11-22 — final v14-final-2 verified

- The PDF builds and structural checks finished on 61736204.2/.3/.4. All source images round-tripped. Local PDFium verified 2,296 anonymous, 4,023 held and 171 appendix pages. Inspected 58 anonymous overview sheets, six full-size science pages and the cover. Some colorbar endpoint labels are close and dense scatter overlays saturate.
- Finalizer and held archive finished on 61736204.5/.6. The standalone anonymous ZIP has five entries, with byte and CRC checks completed. The matching held PDFs/metadata remain private. All 16 key, proof and metadata files copied into the private NERSC personal project were hash-verified (7,204,800 bytes).
- Updated the public readiness receipt, protocol and science report. The seal validates the current package hash. User assessments and context reveal remain later review steps.

## 2026-11-22

- Step 61736204.0 completed packs 2–11 in 59:40. At 765 received views, 61736204.1 verified all output hashes and created the new source-bound plan for the same 163 units. Cancelled held alternative render array 61735557 and held 61734170 while the exact anonymous and held stages run in 61736204.2 and .4. The 171-page appendix from 61736204.3 passed an independent local all-page render and bounds check. User review remains gated by the remaining page, privacy and durable-copy verification.

- DELVE depth step 61736243.3 completed in 44:59. 325 of 338 indexed positions have valid paired g/r apertures. Seven positions lack a valid public DELVE aperture and six lack a valid DR11 aperture. Median LS minus DELVE is +0.056 mag in g and +0.032 mag in r. The shared-scale 61736243.7 atlas binds the accepted DES, DELVE and PS1 manifests and passed local image QA. Cancelled held duplicate 61736181 and closed the science allocation.

- All ten remaining 10/15 pc native runs in 61734749 completed. Slurm step 61736243.6 verified all twelve native source proofs and both depth arms. Initial detections 446→534, final associations 557→617, PSF associations 393→482, hard selection 86→108 at baseline and 144→188 at deeper limits. Baseline spatial 5/6→6/6 and deeper 6/6→6/6. Verified the table hash and plotted the same realized source pairs. Cancelled the held duplicate acceptance 61734780.

- Completed and checked the four matched-budget A control comparisons. Gemini I is the only deeper recovery. Aquarius IV, Sextans II and DELVE 7 failed both catalogue limits. Older fields omitted the recorded path because their full peak CSV sits next to the original manifest. Added the existing legacy file location and verified row counts against the saved scan. Retried only the two affected controls in steps 61736243.4 and .5, preserving the exact registered test fields and calibration blocks. Synchronized both registrations and the eight measured rows. Cancelled the held duplicates.

- PS1 step 61736243.0 completed in 4:47. Verified all output hashes and the Aitoff visual. 412 of 417 matched aperture positions passed. Median LS minus PS1 observed 10σ depth is +1.198 mag in g and +0.798 mag in r. The remaining five positions lacked a valid aperture in one of the surveys. Cancelled the held duplicate 61735663.

- Job 61736238 measured archived baseline point-source counts at 1,930 Galactic sample centres. Verified the map and every aggregate hash. Median faint point-source density 2,701 per usable deg² and median PSF fraction 21.5% under the unchanged g/r cuts. 283 archive entries omitted during selection lacked the non-owned core area needed for these counts.
- Interactive allocation 61736243 runs the receipt-bound PS1 and DELVE apertures and the three remaining deeper A controls on compute steps 0–3. Existing pending jobs 61735663, 61736181 and 61736182 were held first. Cancel an alternate job only after its replacement outputs pass, or release it for unfinished work.

- Job 61736167_0 completed the two outstanding views of pack 0 in 54 s. Confirmed all 128 initial views. The ten queued packs in 61735557 had never started. Held those tasks after getting shared interactive allocation 61736204, and started exact pack rendering in four parallel ranks on step 61736204.0. Logs show packs 2–5 running. Preserve the held queue until the interactive result is accepted. Rebind 61734170 after every view receipt is present.

- Job 61735798 completed the Gemini I blind comparison. Six nearby owned fields (65.580 deg²) set 19 groups for each depth at the same budget. Baseline missed and the deeper A scan found a peak 0.988′ away at μ=20.50, 0.104 mag above the adopted distance. The first pilot 61735762 passed a model path without loading the template. Corrected the scanner call and verified the replacement registration preserved every field and parameter. Remaining controls are queued in 61736182.
- The DELVE DR3 catalogue-matched cone has no corresponding SIA image at the original position. The official DELVE cutout service returned native SCI/MSK/WGT in a positive test. The first 12 geometry-only samples had no public SIA rows. A truncated TAP metadata attempt was replaced by eight verified RA slices in 61735863, yielding 41,918 tile centres per band. Job 61736109 matched all 12 archive-indexed pilot positions. Wider DELVE run 61736181 is submitted for 338 cells.
- The held shared resumption 61735679 had not started. Rebound the assembly to 61736167 and 61735557, and started 61736167 to render the last two views of the original task 0. All 126 existing receipts remain reusable.

## 2026-11-21

- Sampled 447 shared DR11–DES Y6 aperture depths from the two official DES weight-derived maps and native DR11 inverse variance in 61735544. Switched the first attempt 61735499 to the existing Shapely environment after its import failure. Verified the output hashes, data rows and map. Median differences are +0.147 mag in g and +0.110 mag in r.
- Job 61735643 measured three shared sky positions for PS1. Checked 2,304 service-cutout pixels against the exact linearized native variance in each band. The 95th percentile relative differences are below 0.000031%. Submitted 61735663 for the full 417-position PS1 grid.
- Slurm 61734142_1 completed. Task 0 timed out and the ten never-started regular tasks were migrated to shared CPUs under 61735557. Registered 61735679 to resume only task 0 from already validated pixels. Rebound the still-pending assembly 61734170 to both shared jobs. Checked 126 completed view receipts before the retry.

- Job 61734776 completed in 53 s. Verified catalogue-context and same-record C statistics for 10,169 ungraded provisional positions, with the accepted WCS-area denominators. Added the aggregate figure and linked all five measured scientific figure classes.
- 61734536 finished both native radius cases, and 61734735 accepted them. One common-support population on CCD background 1 has correct blind position and distance in both radius and depth arms. Increasing the radius from 10 to 15 pc adds nine native final associations, 17 PSF associations and three/five hard-selected associated sources at baseline/deeper limits. The other ten images are in shared CPU array 61734749, with dependent acceptance 61734780.
- Fixed-position controls 61734221 timed out using dense masks at each position. The retry 61734663 completed in 64 s using row sums for the same disk and annulus counts. The calculation reproduced 480 exact test aperture pairs and checked the original target and first accepted control on each real field. Verified 12 rows from 1,504 area-matched positions. A deeper A comparison at a matched budget takes precedence over a standalone likelihood scan.
- TAP ADQL geometric functions were not accepted by the current Data Lab endpoint. Bounded indexed-coordinate queries followed by local spherical filtering succeeded in 61734659. The DES/DELVE comparison tables pass SHA256 verification. Added a five-field flux-error comparison with source-percentile bars.
- NERSC 61734425 completed in 38 s. Verified the matched LS–PS1 physical-background depth table and map by SHA256 and visual QA. Same-position median dereddened 10σ source-noise differences are +1.33 to +1.57 mag in g and +0.64 to +0.89 mag in r. These three fields do not determine catalogue- or system-level completeness.
- Registered a bounded common-stamp 10/15 pc experiment with two original 100 kpc, target −3 proxy IMF draws and three CCD backgrounds. Job 61734536 started its first paired native extraction. No new response or recovery is accepted until its source and stage measurements pass.
- User confirmed the six-panel format. Hercules 61733738 used the historical holdout scan and 1,592 saved local probabilities, exactly recovering C TS 91.019737 within numerical precision. Both smoothing-scale images passed hashes and visual checks. The 4.2′ core has 351 selected PSF sources, 140 passing the CMD band.
- Registered all 765 frozen retained views without changing the 163-unit draw, source fits or original page evidence. Six exact-source pilot views 61733737 and native blank 61733838 passed image checks. PDF pilot 61734147 verified 4 anonymous pages with a standalone ZIP/blank form and 7 held pages against exact source pixels. Full render array 61734142 and dependent assembly 61734170 submitted. HOME capacity is 40 GiB with 39.60 GiB used; preserve the old archive and retain local capacity for the new validated package.
- Verified Slurm terminal receipts and synchronized the public outputs from 61733121, 61733122 and 61733147. The extended known sample has 49 spatial A matches among 67 eligible objects. All 49 have existing same-record C fits. Verified source/output hashes, checked the three Galactic Aitoff maps visually, and kept the candidate layer on NERSC. Same-sky depth differences remain open.
- The four fixed-centre diagnostics use original field caches, native areas and templates. At the nearest frozen distance grid point, deeper Gemini I and Sextans II show the largest increase in nominal score. Preserve the diagnostic labels and test against blanks before considering independent C search. The Data Lab probe returned HTTP 502.
- The user requested the earlier scientific multi-panel visual style. Slurm 61733126 and 61733191 are cancelled. Wait for style confirmation before the sample redraw and keep the old package withdrawn.
- Natively read latest full Pro message 9ecab5b4 and recovered project at bcc0f7e. Registered the multi-part goal in PLAN.
- Verified every original 75-case release file against the NERSC copy and the v14-final-1 archive hashes against the accepted HOME receipt. Removed the local v1 delivery and staged deletion of the older public review PDFs/ZIP/forms from main. Prior scientific sources and the private NERSC archive still support the new render. GitHub releases API returned no upload assets.

## 2026-11-20

### 2026-11-20T10:09Z — durable final release accepted and one-time handoff

-61639687COMPLETED19s:21files/1332130160bytes copied to actual HOME with all SHA256verified; observed quota reserve leaves~419MiB. Fresh actual login quota receipt resolves compute myquota limitation; original61639551failed before any archive creation. Local anonymous ZIP hash and all six held artifact hashes match durable manifests. No raw/member catalogues or identity keys are published.
-Final163units/1531anonymous pages/2493held pages/171environment appendix; all4195page renders and image/text/ZIP/form/source-bound checks pass. SourcePNG3853/files5104local checks pass;39overview+6full-size anonymous visual checks actual. Preserve single private permutation and immutable old75hash7900621...b8; no grade/identity reveal/new-system promotion.
-Published final_review_release.json and set final_delivery_statusready only after durable acceptance. README/guide/PROJECT_MEMORY/STATUS/DECISIONS/PLAN/report/checklist now point to one final version; old batch instructions clearly archived.
-Validation: targeted Python parse and real render/archive/release runs; actual pilot release rejected, actual blank real final-response seal rejected before any write. Next user step is one completed assessment table; unsupported physicalPS1/fullselection/abundance remain explicit, no paper work.



### 2026-11-20T10:05Z — actual final all-page QA and durable-copy tail

-61636677 COMPLETED28:28:163units,1530anonymous rasters+cover=1531pages; held2493pages/2295images. Every anonymous/held image round-trips to registered source pixels; passive PDF/text/ZIP/blank forms pass. Local ZIP extraction/all artifact hashes agree. PDFium independently renders all1531+2493pages and checks nonblank/text/object bounds; document cache resets100pages on16GiBRAM. All39anonymous overview sheets and six full-size pages actually inspected; no human scientific grade or identity reveal.
-Observed generic observing-page call supplies field_id but not frozen known/environment labels. Added171page held appendix from all226exact frozen source records and the same private key; every text fragment and every page's render/bounds pass. It preserves missing annotations as not-recorded, not absence or class. Same anonymous aliases/PDF/native figures/C results remain unchanged. Final-release gate now requires this appendix.
-Actual finalizer passes full gates and regenerates the isolated five-entry ZIP with matching inner/outerready flags, unchangedPDF/form/index, draft receipt preserved. Source ZIP is651550247bytes/PDF806692335bytes.61638492COMPLETED33s creates675670933byte private context+environment archive; all six underlying local files match its hashes. Identity key stays separate/private.
-Home-copy61639551 FAILED7s before any destination creation because myquota is unavailable on compute nodes. Actual login-node quota observation shows1.65GiBfree, targetabsent. Bounded retry61639687 uses that timestamped actual observation (<10min), original archive hashes and256MiBreserve; no guessed capacity or unrelated cleanup. Durable-copy completion remains pending until receipt.
-Next: accept actual HOMEcopy, bind durable hashes and final readiness, publish one review release and hand off one blank response table. No optional science grid, paper text, thresholds or source fits changed.



### 2026-11-20T09:28Z — all final source materials complete

-61637110 COMPLETED4:54, six independent source-record tasks/zero failed. Exact selected total226records/752retained modes now accepted and synchronized locally; all saved member/source/central/contributor flags pass. Frozen75and two controls remain byte-preserved.
-61636677 now RUNNING, same dependency owner. Builder must recheck every final source receipt before creating its single private permutation. Large anonymous and held PDFs, full source-pixel/text/ZIP/forms checks, independent all-page render/bounds, anonymous visual overview and durable archive remain pending. No human grades or final readiness claimed.
-Actual retry is the focused positive smoke test of v14_material_retry. Added bounded PDFium document-cache refresh every100pages for local16GiBRAM; Python parse passes, actual large-file validation follows. Chinese review guide explains one row per unit and response sealing before identities/context are revealed.



### 2026-11-20T09:20Z — terminal material tail, source-preserving parallel retry

-61636581_1 COMPLETED6:10, all eight missing records accepted; original frozen allocation verified/skipped accepted records.61634971_2 TIMEOUT29:29, but its largest4mode record completed before termination; terminal receipt census has220/226accepted, six never-started records remaining.
- Registered private terminal worklist with original source/implementation hashes, indices196/154/62/191/9/8.61637110 runs one record per CPU, removing the observed single-worker serial backlog without changing fits or image functions. Initial regular60min request was reduced on the same pending owner to debug29min: the22.4arcmin heavy record already completed; remaining largest radius11.2arcmin(two modes); the five-mode record has maximum5.6arcmin, and the comparable prior retry completes6:10. No duplicate task submission.
- Same pending assembly61636677 dependency changed from the timed-out owner toafterok61637110; readback confirms the new dependency. All source/permutation/material gates remain active. Local219records/734modes pass source member/native flags; full extent finite fractions≥.9716986, no missing centre/member stamp. These are material checks, not human grades.
- Added focused retry driver and Chinese final-review guide. Python parse passes; actual retry run is its science-independent smoke test. No final package or durable archive claimed yet.



### 2026-11-20T09:12Z — retain completed materials and gate final all-page assembly

- Re-read the native latest Pro messages68fa1336/437262c6; no newer instruction. Original material pack61634971_0 completes22:11; _1 times out29:04 leaving eight unaccepted records. Eight-task retry submission is rejected by debug submit-count policy and creates no job. Registered single frozen pack retry61636581_1 verifies/skips accepted records and renders only the missing eight; _2 continues without duplicate ownership.
- Registered61636677 afterok both remaining owners. Actual source/material/old75/control gates precede the one private permutation and PDF assembly. Large outputs remain in registered scratch/final_private until verified durable copies; no draft human review or grade.
- Added final assembly shell, held every-image pixel validator, independent all-page PDFium render/nonblank/text+object-bounds audit, and final anonymous ZIP readiness finalizer. Actual3page anonymous and5page held pilots pass; actual pilot final-release attempt correctly rejects. Full final package/page/visual/durable-copy gates remain open.
- Corrected stale mixed pilot/full fields in final_delivery_status: full formal144pairs/48latent populations/hard1170→1944, with pilot values nested separately. No scientific calculation or conclusion changed.
- Next: accept remaining registered material receipts, assemble exact-source final packets, inspect every anonymous contact sheet plus full-page samples, verify held pages without exposing identity, then archive and deliver once.


### 2026-11-20T08:37Z — accepted science/area/frame/selected-C and final render owners

-61626692COMPLETED1:21,720tiles/source hashes accepted:qualified26886.647579deg²/allordinary28812.390012deg²; qualifiedgross27031.731142before overlap. Area bookkeeping closes unambiguous census sums plus9.736488ambiguity. This is the represented-mask/projection definition, not exact native solid angle or physical-gain footprint.
-61628955COMPLETED46s freezes8981units/103certainty/29strata then draws161(58audit),all75retained.61632493COMPLETED18s registers226source records/24missing/32seeds;pilot61633906COMPLETED24s,full61633996COMPLETED1:50/zero failed,post61634100COMPLETED1:03accepts32modes and registers752material modes. Private sources/keys stay ignored.
-61630564COMPLETED1:00:04;61630992COMPLETED18s accepts144formal pairs:spatial39→49,highest31→43,retained35→47,hard1170→1944. Spatial+6.944pp,[0,14.583]ppcrossed sensitivity; no cell passes frozen>10pp/positive-lower criterion. All2PNGfigures visually inspected after legends moved off intervals; no physicalPS1/fullSF/Cclaim.
-61634471COMPLETED48s verifies exact20-field/original source/scans/members and reuses75oldrecords/226modes without rendering/fitting.61634472COMPLETED10s validates NERSCReportLab5.1.0/pypdf7.1.1on actual3page neutral PDF/pixel/text/ZIP/forms. Local16GiBRAM motivates large PDFwork onNERSC, not a new dependency.
-HOME38.36/40GiB:allversioned.venvs link to one active405MiBbase; no environment moved. No existing personalCFSpath verified, so none created. Onlyprepared_records intermediates moved toregisteredPSCRATCHpath with project symlink; all3previous proofs/outputs identical,old75/release_v2unchanged. Critical final archival remains pending; scratch link alone is not permanent.
-61634971array0–2%2:3packs×8oneCPUworkers,29min/64G.76current source records already prepared;150records/523modes pending at registration,maxestimated worker1018s. Keep all pack/render code fixed and retry actual manifest failures only. Final assembly/native/privacy/page/durable-copy gates still pending; no user grades.

### 2026-11-20T07:40Z — held-context layout and same-owner collector queue adjustment

- Added held scientific-context PDF assembly outside the anonymous ZIP. Actual old exposedP001layout pilot5pages includes source/Csummary and three saved context/condition/contributor panels; every passive-page/image count/source hash passes, all5pages rendered/contactsheet inspected without clipping. Full final selected context remains private until actual user-response seal; no new identity mapping or grades.
- Final material gate requires finite saved C/top-three statistics; alternative order follows neutral DM/scale/position, never Cscore. Old/new evidence proofs still pass, old rasters unchanged.
- All720area tiles complete; pending collector61626692waited in regular. Previous comparable collector61579698measured2:11/417000KiB. Same owner QoS changed to debug with successful readback;10min/32G/source/dependencies unchanged. An earlier invalid memory-unit update was rejected before changes; no job or scientific input changed from that failed command. No duplicate submitted.
- Next: actual collector/frame/selectedsource numericalC and final materials/anonymous/pageQA; accept full144formal paired depth results.

### 2026-11-20T07:35Z — historical saved-material readiness accepted

-61633258 COMPLETED50s: one originalv7qualified record/one saved Cmode/fivePNGs; original scan configuration/template/member identities/likelihood and expected central/contributor images pass. Explicit private PNG/JSON and aggregate plan sync passes local hash/PIL checks. No refit, final source selection, new exposed context or grade.
-This tests the generic historical namespace/legacy saved-membership fallback in addition to previously accepted newR14North/South sources. Missing explicit membership hashes in some legacy normalized rows still require every final selected packet's own saved-artifact/likelihood proof; numerical C coverage alone is not material readiness.
-All three actual area packs complete45:52/47:08/42:47;720tiles present. Samecollector61626692eligible; no duplicate job. Prior comparable collector61579698COMPLETED2:11/RSS417000KiB supports current10min/32G request. Formaldeeper144stillrunning.
-Next: actual area/frame/selected-C registration, complete selected evidence and one full-page/privacy-verified release; accept actual formal144depthresults.

### 2026-11-20T07:25Z — existing C adds distance context without new fits

- Aggregate-only own-record diagnostic of the20benchmark audit: all8spatially matched covered/in-range targets have an existing position/DMcompatible C mode;7have a highestCdistance within0.25mag. Coma bestC18.0 versus literature18.13 restores strict-distance compatibility; VirgoII bestC21.0 versus literature19.29 stays wrong despite another compatible mode. Keep bothblind ranking and all alternatives, and prior forced/special-processing caveats.
- Exact association/catalogue hashes checked; no optimizer, changed detector, truth-ranked production list, independentCrecall or population completeness claim. Final material allocation and new aliases remain gated by current area/frame.

### 2026-11-20T07:21Z — actual qualified-production benchmark crosscheck

-61632872 COMPLETED13s. Current hashed roster has20targets (original18+DracoII/UrsaMajorII);17centres fall in qualified represented masks,15distances inside main grid and12meet both. Ordinary qualified responses:8/12spatial,7/12retainedDMwithin0.25,4/12highest-representativeDMwithin0.25. All222nearby-mode associations retain own source/rank/geometry and anchor flag. These fixed-roster counts are not population completeness or an independent holdout.
-DELVE3/4/5have realgr in prior controls but are outside qualified production masks here; do not call missingimaging. DELVE7/SextansII/GeminiI/AquariusIVare covered in-range non-matches. Coma spatiallymatches but misses strict0.25mag retained-mode endpoint; no detector tuning. Outside-distance targets remain distinct from formal-branch misses.
-Actual mask queries reuse source-bound accepted polygon cache/hash checks on CPU, without vectorizing again. Source/output hashes verify locally; executed source preserved because its descriptive18label is stale against actual20row input. Current code fixes only that string, no repeated science run. README states centre-only/processing/scale/chance-match limits.
-Observed final-PDF label collision prevented before assembly: saved raster alternative labels are local to source versions; final unique page/evidence numbers identify presentations, without renumbering retained raster labels or rerendering old75. New3page local-label pilot passes exact-pixel/text/ZIP/forms and full cover inspection. All actual final sample/alias/material gates remain pending.
-Next: current720tile acceptance/frame/selectedC/materials and formal144deeper owners; final one-time review.

### 2026-11-20T07:14Z — verified evidence reuse and whole-PDF integrity bridge

- Native read_thread reread full latest Pro68fa1336 and adopted437262c6; no newer advice or priority change. Actual selected-C registration61632493 waits for current-area/frame owner, not a second discovery scan.
- Added saved-record task runner:61632605 COMPLETED15s verifies an existing original-source3mode record without rerendering/refitting. Source/member/expected native image/output hashes pass. Final material-plan builder preserves all selected original records, original75 and weak controls, with an OS-private permutation independent of sampling seed; no actual final aliases/frame generated yet.
- All-page verifier passes actual private3page PDF: every embedded image round-trips exactly to registered neutral raster pixels, neutral evidence text/page navigation/ZIP CRC and blank form pass. Visual source annotation/layout inspection and final readiness remain separate. Source-evidence schema checks pass old75,weakcontrol,newrecord. No new identity context emitted or user grades.
- Added gated figure runner for accepted formal144rates and paired sensitivity/conservative bounds; parse only, no full result or figure invented. Preserve Vproxy, finite footprint, shared populations/skies and unvalidated physicalPS1limits.
- Next: accept actual720tile union/frame, run selected missing C, prepare final evidence and one QA-complete package; finish same144formal deeper replay and report actual paired findings.

### 2026-11-20T07:04Z — prepare the exact-source final selected-C bridge

- Added private selected-C registration/execution/acceptance, gated by the actual frozen final frame and original probability draw. It preserves every qualified record at selected positions, reuses complete same-record C, and registers only not-attempted groups with original manifest/config/model. Unique member namespace protects existing accepted products. Partial/unavailable attempts remain explicit; no changed discovery cut, public frame or user grade.
- Extended material registration with explicit selected-record input, a new private output directory and accepted source-bound C supplement. Original readiness plans/renderers are unchanged. Missing own-record C still fails rather than borrowing another source.
- Validation: Python parse, shell syntax and focused multi-source position preservation/missing-position rejection pass. No final selected-C task or final material registration executed yet: frame remains dependent on actual720tile union. Actual area pack0 complete45:52, packs1/2running; formal deeper144 replay running, validator waits. Registered selected-C source registration61632493 afterok61628955. Five existing source-binding/eligibility/member-integrity unittest checks pass (pytest is not installed; no dependency added).
- Next: accept existing area/frame and formal-depth owners, register selected missing C, prepare every selected mode and complete one anonymous release with full material/privacy/page QA.

### 2026-11-20T06:51Z — source-bound new-record materials and completed atlas tail

-61631306 COMPLETED1:34 (3modes/15PNG),61631657 COMPLETED1:09 (2modes/10PNG); original config/template/member/renderer hashes and expected centre/contributor images pass. New exact-source renderer and registration reuse existing numerical/plotting functions; no C refit, final sample/draw or user grades. New context/identity/figures stay private, with only source/raster structural QA until final anonymous page inspection.
-Default bounded readiness subset uses new North/SouthDELVE records outsideold75. Existing SouthPS1main and Southoutsideprimary yielded no cases under the readiness-only small-mode filters; this is not a science non-detection claim or changed final selection. Final frame remains on its separate registered rule.
-Atlas/efficiency tail61629183 COMPLETED22:49;6861current R14raster hashes match terminal counts. Explicit aggregate/figure allowlist sync completed, both full coordinate maps and two efficiency figures visually inspected. Atlas is coarse/all-scope coverage, not qualified union area or human grading. Efficiency plots retain initial catalogue/native pilot scope, not the full144formal comparison or validated physicalPS1gain.
-Next: current720tile union/collector/frame; exact selected C/evidence; full formal-depth144+proof61630564/61630992; one final anonymous package.

### 2026-11-20T06:12Z — formal depth pilot accepted; full same-population replay queued

-61629992 COMPLETED10:27; independent source/result validator61630419 COMPLETED20s.18paired cases/6latent populations/3skies pass actual mask/core, engine, template, source85hash and monotone hard-member checks. Formal spatial5→6, highest-correct5→5,retained-correct5→6; hardmembers132→230. This is one six-cell repetition block, not a population conclusion.
-Pilot summaries preserved under pilot_frozen before full writes. Full61630564registered90min/24CPU/192G, same144catalogues and verified18caches; remaining126scans only. Full proof/paired registered crossed-resampling and simultaneous conservative bounds follow. No new physical grid, source extraction,C or physicalPS1response.
-Old75additional coverageQA:225/226extent canvases fully finite; B009outer border97.17%finite in bothbands,central/member stamps complete and raster inspected. Partial canvas retained/visible; no human grade.
-Current area index61626647COMPLETED27:47/all8341cachekeys, source8094b69a21510971. Existing3tilepacks/collector/frame remain current owners; atlas61629183running. No final area/draw/review release yet.

### 2026-11-20T05:48Z — pair the deeper arm with the actual formal policy

-Scientific bottleneck: formal baseline39/144 cannot pair with legacy deeper64/144 (different grid/mask/cuts). Freeze an alternative deeper replay of the same144catalogues/48latentpopulations/three skies, formal grid/mask and existing0.3budget A_deepcut7.520695022636638 from the original61.1deg2calibration. Mother limits24/23.5; baselineproduction6.137901unchanged. No new parameter node, extraction/population, C or physicalPS1response.
-Versioned engine fork differs only19insertions/10deletions, preserving original baseline code/products. Distinct cache/products/arm and input hashes. Registration/configuration recipe agreement, Pythonparse/bashsyntax and explicit old/new diff pass. Same source/config/data and shared-realization/mask/result QA must pass pilot beforefull.
-Pilot61629992: first6frozen trials×3backgrounds,24allocatedCPUs/three8CPUworkers,debug29min/128G; submitted,notmeasured. Metric is paired formal spatial/DMresponse,selectedmembers and blank behavior, with actual negative/null outcomes retained. Mainline production/review owners untouched.
-Next: accept18pilot cases, then same144fullreplay only if correct; currentarea and finalproduction/evidence gates remain first operational priorities.

### 2026-11-20T05:28Z — current production/C/mask inventory accepted

-61627306COMPLETED7:42. Historical ledger10356qualified records/10169provisional positions,all75identities retained;8704records/20362required seeds complete,1652records/2546seeds not attempted. R14increment alone9070records/9007associations remains separate. Source/ledger/C aggregate hashes pass locally (115registry,6ledger,727Cinputs). No result is a confirmed system.
-Actual8345mask records:7511qualified,824development,4knowncontrols,2regression,4notqualified.306source-bound analysis-role overrides; masks/cuts unchanged. Qualified gross27031.731142deg2 is a sum before overlap and is NOT area; current source registration8094b69a21510971 now feeds same61626647→61626690→61626692.
-All10356records have unique exact-source region binding across10mask strata;2544historical blind modes retained. Finalframe same pending61628955 released after deployedcode/configSHAreadback, with unchanged quota/seed/geometry. No frame/draw until actual720tile acceptance.
-Next: exact represented-mask union, finalframe/selected-record C/evidence, privacy/pageQA and one final human package. Atlas-only tail61629183retains its original owner. No discovery-cut change, user grades, PS1physicalgain, abundance or manuscript.

### 2026-11-20T05:23Z — correct final-frame region/history binding before any draw

- Actual qualified ledger labels include historical batch paths; treating those as regions would multiply review allocations and prefer small-batch maxima. The imported production eligibility helper also accepts R14paths only. No final frame/draw exists. Same queued owner61628955 held before deployment.
- Finalframe now uses qualified mask hemisphere/census/extension regions, within-region empirical A/frozen-cut percentiles and all qualified historical blind modes. Original quota/seed/geometry/original75 unchanged. Historical/extension label smoke passes; stale local inventory correctly fails full binding (7994matched/1582newer records absent), so current-source QA waits for existing post inventory rather than weakening the guard.
- Current-source follow-up:61627306COMPLETED7:42; all10356record bindings match exactly one of10actual regions, including2544qualified historical blind modes. Full mask inventory has7511qualified/824development/306source-bound role overrides. Same pending frame owner released after deployed hash readback; still no final frame/draw until720tile area passes. Next:selected source-C/evidence and final privacy/pageQA.

### 2026-11-20T05:15Z — recover only the timed-out snapshot tail

-61470267 TIMEOUT1:00:22. All regional outputs/status and current-owner catalogue manifest were written before the large WCS footprint atlas finished; log records actual time-limit cancellation. Running extension had been denied. No blind scan/C fit is missing from this timeout.
-Closed-source hash gate61629166 COMPLETED29s: current-owner all6891terminal regional counts and every catalogue input/output pass. Local explicit-allowlist sync verifies all777input/output hashes (772catalogue sources); catalogue includes16410all-scope source records/60625modes, not formal discoveries. Same post61627306dependency readback changed to afterok61629166; area/setup/tile/collector/frame owners unchanged. Separate61629183reruns only atlas/efficiency at2h/128G based actual~62GiB atlasRSS, not full peak aggregation. Both are submitted, not accepted.
-Files: closed-snapshot validator/wrapper, tailwrapper and handoff/execution receipts. Validation:Pythonparse/bashsyntax, actual Slurm state/log/spooled priorstage receipts/dependency readback. Next: accept gate and current production/mask chain, final frame/selected C/evidence and one release.

### 2026-11-20T05:12Z — register source-gated final review allocation

- Added final_population.py/wrapper and predeclared allocation config. The existing5arcmin bounded complete-link algorithm retains every production position/all source links and crosspacket adjacency. Original75certainty, five compact priority units per region, then two-per-region/quantile-bin SRSWOR with positivepi and no postdraw proximity discard. Weak controls separate; identity/selection keys remain private. No discovery-cut change, fitted C or user grade.
- Job61628955 follows accepted current area collector61626692; before frame/draw it checks allscan terminals/current inputs/720tile area/frozen identities. Submitted does not mean frozen/drawn. Pythonparse/bashsyntax and actual three-position chaining/lost-position invariant/non-Slurm freeze rejection pass.
- Next: complete existing global/post/area chain, accept actual frame, then exact-record selected C/evidence and full-package privacy/pageQA.

### 2026-11-20T05:07Z — all original75 materials and weak saved controls accepted

- All10original preparation packs61623753 completed; full proof61626094 COMPLETED58s verifies75/75cases,226saved modes and1223retained PNGs, original release hashes and zero image gaps. Explicit PNG/JSON allowlist sync completed; local hash/PIL verification matches all1223. This includes preserved attempts, not1223final pages or final package QA.
- Saved weak controls use original blind-source/config/member packets without refitting: DELVE5 retry61628355 completed3:25 (7modes/35PNG); DELVE4 61628616 completed2:53 (6modes/30PNG). All output/member proofs and expected images pass; three full rasters per control inspected. First D5 attempt61628262 failed26s because deployment lacked existing public aggregate seed/fit files; their original archive hashes matched, and only those allowed tables were restored.
- Files: saved-field preparation runner/wrapper/config, aggregate acceptance/execution receipts and current scientific records. Validation: real Slurm products, Python parse/bash syntax, local PNG/hash checks, sampled raster inspection. Private images/context remain ignored; no user grade, independent confirmation or current-policy recovery claim.
- Next: accept existing global snapshot, corrected production/source post and current-source area union; freeze final universe and select/prepare new-case evidence and probability audit, then one final human release.

### 2026-11-20T04:37Z — retain the frozen analysis split in mask classification

-Observedrealmetadata:outsidecensusoriginalfirsttenfieldsallmanifestpilot_eval,whilethealready-frozenfieldledgerassignseveryfifthpilot_dev. Maskinventorypreviouslyusedonlyoriginalrole,somiscalledrejectedcalibrationfieldsunqualified/unknownratherthandevelopment.
- v14_production_masks.py now uses the analysis ledger only when its manifestSHA matches,retainsmanifest_role,andrejectsconflictingroles. Frozenmanifests,detector,sourceeligibility,actualrastersandgeometrycachekeysunchanged. Newpostwillmeasurefullclassificationcounts;no inventedarea/result.
- Validation:Pythonparse,twoactualfieldrolesandstale-sourceguard,targetedproductionregistrytests2/2pass. Newhelperdeployedbeforependingpost;underlyingqueuedgeometrymethodsunchanged. Mainaggregateisactivelyreadingactualsourcefiles,notstuckonlock;running-timeincreaseattemptisdeniedbySlurmuserpolicyand1hremains,sofollowactualcohortprogressanduseboundedmanifestrecoveryonlyifneeded.


### 2026-11-20T04:27Z — inspect actual spooled batches and remove a duplicate snapshot

-Rootcause:3-day-old Slurm snapshots retain oldshell bytes,not today's v14_finalize.sh. Actual61470267/61470508bothSHA60ebf1b9…/snapshot; neither includes new historicalproduction/registry/ledger/Ccoverage. Source copies preserved. This would leave the post-check on a stale ledger while repeating the full6,891-field aggregate pass.
-Corrected postwrapper adds missingintegration before checks. Firstnewsubmissionrejects completed61623103controllerdependency(nojob); retry61627306depends onlyonrunning61470267and validates accepted C products itself. ExecutednewpostSHAec75cfac…matchesregisteredsource. Setup61626647rebound afterreadback; whollypendingold61625808andduplicate61470508cancelled/zeroelapsed. No runningwork/scientificinputs altered.
-Files:archivedexecutedshells,postwrapper,handoff/currentexecutionreceipts,memory/status/decisions/plan/gates. Validation:bashsyntax,actualspooledbytes/dependency/QOS/terminalreadback,existing16Cproofs. RecheckednativeProthreadlatest68fa1336unchanged/fullmessage; current prompt remains active.
-Next:acceptedrunning snapshot→correctedhistorical/sourcepost→currentmaskindex/union,old75preparation/fullproof,thenfinalselection/evidence/privacy-pageQA. No intermediatehumanreview or manuscript.


### 2026-11-20T04:19Z — all outside C accepted and current-source area chain registered

-61623103COMPLETED36s;16same-source shards/979groups/3102modes allcomplete. Explicit5-filename C/source allowlist synchronized; every proof/input hash matches locally. All6891scan terminals unchanged. Global61470267isrunning;61470508follows; no duplicate snapshots/fits submitted.
-All8cache vectors complete(8341ordinary immutable keys). Current source/qualification union queued:61625808post-source/Ccoverage→61626647revalidation/index→61626690three8workerpacks→61626692collector. Existing polygon-only algorithm unchanged; old actual worker RSS≤4,623,296KiB/runtime≤34:57 supports128G/90min. Pythonparse/bashsyntax pass; current union is submitted,notmeasured. Keep these executed source hashes fixed until completion.
-Files:accepted16Ctables/proofs,sourcepeakaggregates,resource/executionreceipts,currentareaadapter/wrapper,andscientificmemory/status/decisions/checklist/plan/report/gates. Rawstars/pixels/memberarrays remainNERSC. The979source groups/3102follow-up modes do not imply discoveries. No human grading/newaliasdraw/PS1physicalgain/manuscript.
-Next:accept existing globals/commonclockproduction/Ccoverage/area;finish75privateevidence thenfinalselectednewcases/probabilitysample/evidence/privacy-pageQA and one human package.


### Final old-case evidence integrity pilot and neutral PDF headings

-61626244COMPLETED1:16:original B029saved mode/config/member/raster proof passes,including immutable original release PDF/ZIP hashes and10retained PNG integrity checks. Full75validator61626094waits for61623753; no final source universe or human grading certified.
- Added independent neutral alternative labels to PDF page headings and the shared-g marginal-error caveat on its cover. Actual3-page private output regenerated; all3rasters inspected,text/metadata/ZIP/formprivacychecks pass. Additional P003phase-one andB007full-extent rasters inspected; no scientific grade assigned. Does not modify running renderers or fits.
- Code: v14_accept_prepared75.py and narrow v14_stage1_pdf.py assembly change; aggregate QA/proofs/execution receipts. Pythonparse,real Slurm proof,Poppler rendering and actual ZIP/PDF/form checks pass. Old75unchanged; final production/C/area/newselectedevidence/sampling/fullpackageQA remain open.


### 2026-11-20T03:51Z — actual native PS1 consistency rejection and final sealing preparation

-61625458COMPLETED8:21/operator0,20calibrator-band measurements. Only r passes predeclared0.05mag/0.2arcsec bright bounds. Read-only61625886COMPLETED42s verifies finite injected patch flux to1.1e−6;grizcentroids~−0.5pixel,corrected PSFfluxratios0.861/1.046/0.922/0.941/1.002. Preserve failure/finite-kernel/local-PSF/aperture/coordinate limits;no correction or physicalPdet.
- Existing Cmain3/7andextension4/5advance;cache1COMPLETED4:48,2/3running after measured-resource QOS amendment; original owners/inputs/limits/science retained. Post-integration61625808registered after both originalglobals and exactCacceptance, no duplicate fits. Old75time60minstillpending;no manual review.
- Files:PS1audit/proofs,post-sourceCcoverage/WCSregistrationwrapper,generic final-stage response seal,protocol,memory/status/decisions/plan/report/deliverygates,resource receipts. Validation:Pythonparse/bashsyntax,actual Slurm/read-onlypixels,real private draft rejected without seal. Original75/numeric review hashes preserved.
- Next:finish existingC/cache/materials,common-clockfinalproduction/union/sampling/evidence/privacy-pageQA;one finalhumanrelease. No extra PS1recipe tuning/newphysicalgrid/manuscript.


### 11:39 CST — actual PDF/context QA, cache warming and PS1 mean-signal attempt

- Follow-up: exact pending C seeds are main24/79/190/10/28/70 and extension62/31/407; completed510-seed/23:07 and459/27:20 runs justify one-hour pending limits. Same owners retained; main24-seed task2 and one cache shard use bounded debug. Main3/7 and extension4/5 start after amendments. Old75packs pending limit90→60min based registered max37.35worker-minute estimate; no science/source/Nice change. Post-snapshot Ccoverage/mask-registration61625808 follows both existing globals and outsideacceptance. Generic final-stage sealing tool rejects actual private draft without writes; final human grades/release still absent.

- Observed clipped CMD titles in actual private PDF/context rasters; two narrow plotting repairs preserve all saved fits and old outputs.61624220COMPLETE46s;61625386COMPLETE1:36. Revised context/phase-one rasters inspected. Exact74case batch61623753 held only while all tasks pending, hashes verified, released same owner; no remaining user hold. Numeric review.py unchanged.
- Geometry main-env61623948FAILEDmissingShapely; existing area-env61624254COMPLETED3:15. Registered8341unique ordinary masks,6269cachehits/2072new. Pilotvector61624433COMPLETED4:57;remaining61624957submitted. No final qualification/union claim.
- PS1kernel61624929complete;mean-signal61625226SlurmCOMPLETEDbut operator5beforephotometry (emptyprimary/NAXIS0/cameraSIMPLE). Archived executed source and proof. Fix places linear pixels/native skycellheader onprimary;61625458submitted,notaccepted. No photon-noise or physicalPdet claim.
- Files: plot/old75sourcehashplan/amendment,privatePDFassembler and aggregatepilotQA,area warm wrappers/execution,PS1kernel/meanprobe/config/failure proof,scientific memory/status/decisions/checklist/plan/report/gates. Commands:Slurm/explicitallowlist rsync/Pythonparse/bashsyntax/actualrasterinspection. Raw data private onNERSC;finalaliasdraw/usergrades/package/manuscriptnotstarted.
- Next: existingoutsideCacceptance/globalrelease;acceptevidencecases/cache;finalcommonclockarea/sampling/evidence/privacy/pageQA. Original144/finite-light/size/backgroundlimits retained.


### 10:24 CST — all registered DR11 scans terminal; native PS1 photometry and old-75 preparation

- 10:46CST follow-up: largest-extent retry61623142 COMPLETED4:07,1mode/full2rh grfinite1.0each/89.6arcmin square at3.84arcsec overview pixels plus retained central detail; full raster inspected. Both private pilots have matching hashes and93PNG integrity checks; only2full-raster visual samples so far, not final page QA. Initial74task×1h request rejected before job creation on aggregate admission estimate. Same74cases now source-hash-frozen in10packs61623753,4independent cases/node and2nodes concurrency; no new sampling/fit changes/overlapping owner.
- Follow-up: five-band61622347 COMPLETED8:09/operator0. Comparison61622975 completes:11381rows/band,3944matchedgri/3937same-ID; descriptive primary/selection/stellar-truth equivalence remains unvalidated. Largest-extent61622790 FAILED6:51 at radial histogram boolean-weight casting, after actual image/context rendering; fixed weights to float and passed a targeted boolean-mask smoke, retry61623142. No fit changes or broader batch submitted before this QA. Acceptance61623103 registered after both outside C arrays; it validates all16shards and retains failures, without duplicate fitting.
- ab audit: 6,861 complete + 30 zero-valid-gr = all 6,891 registered fields; 174 retries accepted / zero uncovered. All unusable fields have zero valid area. Terminal acceptance binds every field and audit source; summed owned area 24,481.307990 deg² is not the final historical union. Existing regional C/aggregation owners retained.
- Native g 61621698 completes with 4,057 sources / 582 PSF stars. Root cause of initial call failure: archived help advertises -nthreads, compiled macro accepts -threads. Failed proof/source retained. Same-cell comparison 61622108 descriptive; identity audit 61622217 finds native STK_ID4297531 plus neighbouring IDs in catalogue rows. Corrected exact-image 61622359 completes (2,146 quality-g matches, median delta −0.00480 mag); no fitted zero point. Initial stack61622134 fails before operator start on incorrect unique-ID assumption; corrected five-band61622347 running.
- Mandatory old75 driver pilot61622229 completes 22 modes in7:25 / ~1.7GiB observed peak, without C refitting. Outputs stay ignored/private. Inspection finds96/226 modes exceed central-image cap; new full-extent gr/radial supplement and largest-angular pilot61622790 address an observed evidence gap before bulk preparation. Old75 hashes unchanged.
- Files: ab field audit/terminal proof, actual PS1 schemas/comparisons/operator runners/failure records/source archives, old75 task registration/private renderer driver/full-extent supplement, scientific docs/plan/gates. Validation: real Slurm outputs, exact catalogue/image hashes, Python parse/shell syntax, all 722 catalogue input hashes; actual terminal field uniqueness/count checks. Raw/per-star data remain NERSC.
- Next: finish original regional C and final aggregation, common-clock union/identities/funnel, accepted private evidence then one final human package. Physical PS1 equivalence/response remains open; no new grid, grades, candidate promotion, abundance inference or manuscript.

### 10:00 CST — historical C complete, source refresh accepted, PS1 core built

- All 99 historical priority fields / 269 records / 467 modes accepted. Jobs 61617692/61617693 complete; pending 61617693 moved to bounded debug only after measured pilot throughput, preserving the same owner. Catalogue/ledger 61619421/61619423 complete; 722 source hashes match, all 75 old identities preserved. C coverage is now 7,924 records / 17,853 seeds complete, 1,652 / 2,546 unattempted.
- aa audit: 6,824 complete + 29 zero-valid-gr / 6,891; 38 remain, 24,473.889020 summed owned deg². All 174 retries accepted; no uncovered retry. Outside-extension C has started. No discovery/cut/selection change.
- Saved-context pilots 61618104/61618873 validate null and positive-membership saved fits without optimization; six full rasters inspected, zero missing expected stamps. Plot-only phase markers prevent false isochrone bridges. Private context and old 75 preserved; no final review release.
- Serial Ohana generation 61619695 resolves parallel non-atomic header race. Core 61620144 succeeds after compiler-driver legacy `-fcommon`; no numerical source patch or broad database installation. Native PS1 acquisition 61621032 completes 20 products / 676,002,240 bytes / 6,950 same-cell references. New single-band preflight 61621526 submitted, not accepted or DR2-equivalent. Raw pixels/sources stay NERSC.
- Files: historical C aggregate/proofs, refreshed catalogue/ledger/C coverage, y/z/aa audits, saved-context renderer/public QA, plotting marker, isolated IPP build and native acquisition/preflight scripts/metadata, scientific memory/status/decisions/checklist/plan/report. Commands: Slurm, original-source hash checks, explicit allowlist rsync, Python parse and shell syntax. Final full-search/area/evidence/sampling/privacy/page gates and physical PS1 validation remain open. Next: existing scan/C owners, real blank operator check, then common-clock final production and one human package.

### Original-configuration historical C pilot and registered backfill

- Newv14_historical_C.py registers269qualified historical priority records→99fields/467source modes. Every original manifest iscomplete and has identical current configuration plus original stellar-template hash. Task/source/model/config hashes frozen; source-specific archive mappings explicit, no R14Cborrowed.
- Pilot61617524task30COMPLETED54s/2854892KiBMaxRSS;5groups/6modes/6member artifacts pass source/config/seed/membership validation. Added explicit historical config path to Cvalidator, preserving existingR14default.
- Four bounded sequential packs61617692cover97remaining fields/342modes;regular61617693covers119-mode task93. Original467modes unchanged; numerical only, no discovery/threshold/sampling/grade change. Accepted field proofs verified/skipped on retry.
- Files:configs/v14_historical_C,source/config-bound runner/pack,validator,pilotaggregate/proofs/executions,science memory/status/plan. Validation:Pythonparse,actualall99metadata/model checks and six-modeSlurmproof. Corrected only locally generated priority-audit CSV line endings; no scientific rows changed. Previous git diff check reported CRLF after staging; next staged check must pass before commit. Old425source/75identityfacts unchanged; rawmembers remainNERSC.
- Next:followbackfill and existingfullsearch/outsideC, refreshcoverageonlyafteracceptedoutputs. Preserve finalone-reviewgates; no manuscript or extraPS1installation.


### 08:23 CST — interim unified C ledger and score-hidden real-data renderer

- x6566complete+29zero-valid-gr/6891,296remain,24381.922789351847summedowneddeg²;174retries accepted/zero uncovered. OOM-m04C535modes/203groups/399member artifacts accepted.
- Catalogue61616596COMPLETED4:08; ledger61616597failed on stale global regional counts. Root cause:SouthDELVE3275vs4132/SouthDES1410vs1482;v14_production.py now checks current comparison count AND unchanged frozen cut, preserving both clocks. Retry61617103COMPLETED4:27:9576historical+R14records/9403positions,75identities preserved. ExactC7655records/17386seeds complete,1921/3013unattempted;allR14existing-priority rules covered,269historical priority gaps. All425source hashes match local sync; old catalogue backed up remotely.
- Newv14_phase1_panels.py private native pilot61616923COMPLETED45s/oneold mode:unweightedpositions/CMDerrors/nativegr/exposure,gr100%finite,fullrasterQA. No scores/probability/contributor order/environment labels. Original75unchanged; private crosswalk/raster ignored. Final all-mode/evidence/PDF/privacyQA remain open.
- IPPOhana61615369failed16s(Werror formatting),61616642failed27s(common symbols),61617028failed1:36(generatedheader invalid Ntoken). Only warning/compiler compatibility flags/libraries, no numerical-source patch/fullapplication or database suite. Originalexecuted wrappers/loghashes preserved; stop broad installation. PhysicalPS1response remains unknown.
- Files: unifiedcatalogue/sourceCtables/production/history/Ccoverage/checkpoints;source-clockfix;unweightedrenderer and publicpilot acceptance;IPPexecution/failure/sourcearchives;science/status/memory/decisions/checklist/plan/deliverygate. Commands:actualSlurmmetadata/candidate computation,explicitallowlist rsync,Pythonparse/bashsyntax,3targeted existingunit tests(allpass),realrasterinspection/hashchecks. Raw/member arrays remainNERSC.
- Next: source/config-bound historical priority C, existingfullscan/outsideC, then final union/identities/evidence/probability sample and singlehumanpackage. No interim grading or manuscript.


### 07:27 CST — fixed-population native size response and association bounds

- Completed all24native cases/48paired-depth rows:8existing bright10pc populations shrunk to3pc across3original skies, identical rendered members/intrinsic light.61608931all5packs COMPLETED11:44/13:38/12:52/11:44/17:13;collector61610213COMPLETED1:57. Stage proof reproduces original exposure/final/PSF/hard counts; original144immutable.
- Final associated catalogue members2347→1032;PSF1709→719;hard384→197base/616→284deep;CMD384→176/613→258. Exposure>99.9%. Mean final/rendered fraction33.04%→14.49%,pairedΔ−18.55pp,exploratory95%[−20.89,−16.07]under shared-pop/background bootstrap. No new blindPdet.
- Association audit61613306COMPLETED26s: all0.8arcsec max-cardinality final/PSF/hard counts equal greedy;1.6arcsec final2380/1045and hard unchanged.3rh catalogue-minus-blank2073→733;member-neighbor fraction12.66%→62.91%,blank proximity~1–3.4%without consistent rise. Supports separable-source loss before classification/CMD, not association implementation. Added actual graph smoke catches a case where greedy1/max2 and empty-input handling; passes.
- w23:20Z6545complete+29zero-valid-gr/6891,317remaining,24375.34227237654summedowneddeg²;174retries accepted/zero uncovered. Ctimeout-q03 632/406andOOM-m01 433/118accepted by exact-source/seed/member hashes. Full common-clock production and final review gates remain open.
- Verified officialIPP source archive151700998bytes,MD516021a46323a79c04432bb839e353f34,SHA3a8cf08538b1ed23d130abe8a41a5ac1ccccb52dade488fc355d5f172f1b3cb4. Build probe61613456(COMPLETEDbutfailed_psLib) shows missingCFITSIO/floatFFTWdev.61613934buildsCFITSIO but vendor runtime-onlyFFTW skips headers/pkgconfig. 61614223force-builds floatFFTW3.0.1, then actualpsLib compilation fails on optionalMySQL mysql_com.h. 61614542documented database-disabled/debug-build reconfiguration reaches later compilation and stops on bundledOhana/kapa.h. All executed-source versions/logs are preserved; no fullDB/Perl install or PS1response claim. Old executed probe source archived. Public raw-pipeline availability and stack-level photometry reproducibility remain distinct.
- Files: paired full acceptance/stage/uncertainty/geometry/association/core tables,scientificPNG/QA;source-boundCproofs,w audit,IPPsource manifest/isolated build wrappers/failed executions;science/memory/status/decisions/plan/checklist/delivery gates. Commands: actual Slurm native/stage/audit;Python parse,graph smoke,real-data aggregate scripts;PNG full-raster inspection. Raw images/per-star arrays remainNERSC.
- Final-review renderer inspection found old evidence uses member-probability colours. Registered final phase-one unweighted panels/neutral mode labels, withholding probabilities/weights/scores until reveal. Preserve original75 bytes/prior exposure; no sampling or grades changed.
- Next: finish existing production owners, integrate final source clock/areas/identities/C,then select/render final evidence and one anonymous human package. Advance PS1operator only with actual blank-stack validation. No new detector tuning, unsupported global SF/abundance, manual grades or manuscript.


### 06:25 CST — omitted faint light changes a conditional threshold crossing

- Follow-up: first bounded native pack61608931_0 completed11:44;10/24native case proofs accepted at check. After one debug slot freed, pending regular collector61604183 was superseded by bounded debug collector61610213(afterok61608931), with manifest registration before retiring the pending old owner. Same24-case stage code/configuration; no duplicate active owner. Original frozen75 package/PDF/ZIP hashes unchanged.
- All3registered native faint-light cases and6paired arm measurements accepted. Original extended-bright controls reproduce, and unchanged278bright identities are matched separately from4975new faint truths. Baseline2/3→1/3spatial/highest-correct;deep3/3→3/3spatial,2/3→2/3highest-correct,2/3→3/3retained-correct. Hard bright-member totals58→57/88→88. One selected IMF realization, three fixed skies; no population correction.
- Read-only saved peak audit: bg2base raw/group scores6.504599→5.488268,cut5.789099; peak retained below cut, not merge loss. Same3.1arcmin frame now contains95.90%full proxy light;4.10%outer light remains. Added faint positions and changed photon pixels prevent a pure faint-light causal claim. Original144 unchanged. No threshold change, physicalPS1 claim or extra parameter-grid tuning.
- Actual pilot resources and debug QOS2running/5submitted support bounded native packs. Verified61604174 all3tasks pending, held only during handoff, registered61608931 for exactsame21indices, rebound61604183, then retired old pending owner. No running work interrupted. Frozen producer/config hashes unchanged; Python/shell argument parsing verified. Follow individual native proof files after any timeout; do not repeat accepted cases.
- v22:19Z6529complete+29zero-valid-gr/6891;333remaining;24361.03503858024summedowneddeg²;174scan retries accepted/zero uncovered. C61592117_2 COMPLETED13:14,all784modes/403source groups pass. Others remain registered; final production/sample/union/evidence freeze remains outstanding.
- Files: faint-light summary/score-margin audit and plotting code;3native/3measurement proof sets,paired6-row comparison/summary/figure,source-bound C shard,v audit,native handoff and main scientific docs/delivery gates. Validation: actual all-site control/stage/blind acceptance, saved-hypothesis audit, syntax,65unit tests/2skip; full PNG raster inspected after compact count-label repair. Early attempted audit sync preceded completion and returned missing-file errors; only the successful post-exit0 sync is used. Raw pixels/stellar tables stayNERSC.
- Next: finish all24paired-radius cases and stages; follow333remaining scans and regional C, rebuild common-clock production and final area/identity/funnel. Preserve original75 and one final review requirement. No manuscript writing.


### 05:55 CST — latest Pro review and faint IMF light pilot

- Follow-up05:58CST:61605249 COMPLETED/5:24,native185.2s,5253stars/95.90%full proxy light inside footprint. Native proof passes; remaining two cases61606497 and all-site paired measurement61606498 submitted. Search/C owners continue;61592117_2 now running.
- Fully reread latest68fa1336 via native read_thread (complete5153characters), stored ignored logs/pro_review_20261119_evening_68fa.txt. Prior437262c6 prompt remains;68fa adds explicit faint-light/boundary calibration. Its progress numbers are historical, not current.
- Registered all three original skies for one selected near-boundary draw34: fixed278extended bright members, add4975previously omitted faint members inside same3.1arcmin frame/splice. New faint positions use conditional declaredseed because original generator never assigned them. Full/rendered-bright/added/residualV-proxy light26.267464/23.565137/1.625970/1.076357. Preserve outer residual and calibratedV limits. Original144 untouched.
- Native pilot61605249 debug8CPU64G/29min is running; first input registration passes and DR11.1.0 processing is active. No recovery result claimed. Separate measurement helper preserves blind search and fixed-bright-only matching, avoiding truth-association competition from thousands of faint members. Remaining two sites require resource pilot acceptance; no outcome-based site extension.
- Files: faint-light protocol/producer/wrapper/measurement helper, generated registration configs/aggregate light table, paired-radius summary helper and updated delivery/science/memory/plan. Python parse and shell syntax pass. Next: accept native pilot, measure same-control stages/blind outcomes, run both remaining registered skies; finish existing radius24/search/C owners. No extra parameter grid, interim human review or manuscript.


### 05:44 CST — remaining South DELVE primary C accepted

**61470252_5 COMPLETED/20:01**,1097/1097 retained modes in575source groups pass exact source/seed/membership verification. Its59preserved old fits (52positiveTS) exactly match restarted numerical values and membership hashes. Together with shard04,all311available archived fits match. This closes the original South DELVE4/5 numerical restarts; original2/3 still await registered61592117. Final source-clock integration and selected image evidence remain pending.



### 05:40 CST — fixed-population radius experiment and additional C acceptance

- Science question: original IMF light differs by radius, so isolate native size response using the same eight existing bright10pc populations shrunk to3pc across the same three skies. No new IMF/D/light/background nodes, blind search or Pdet claim. Producer/input hashes freeze24native cases; true-centre scaling and intrinsic griz/light invariance are verified. SFD is recomputed at changed positions; finite original rendered lists and non-identical photon pixels remain explicit.
- Pilot61602484 COMPLETED/10:55:3native cases and6paired-depth rows accepted; parent exposure/final/PSF/hard counts reproduce. Remaining21 cases submitted61604174 (three7-case packs,cap2); collector61604183 afterok. The first submission failed on an expired completed-pilot controller dependency and created no job; accounting+accepted-product hash gates replace that obsolete dependency. Preserve failure metadata. No outcome-based sample extension.
- u21:33Z:6521complete+29zero-valid-gr/6891;341pending fields;24357.978722993823 summed R14 owneddeg²;174scan retries accepted,zero uncovered. Existing queued owners retained. Six additional C shards accepted:3142modes/1351source groups; no distinct-object/global-coverage claim. Extension07 uses explicit legacy provenance, leaving absent run-start metadata unknown. Shard04 old252fits/208positiveTS match all common scientific values and immutable membership hashes exactly.
- Files: paired-radius producer/stage scripts/wrapper/protocol/generated configs/registration and pilot aggregates; C legacy-audit flag and partial comparison helper; six accepted C aggregate shards; progress_t/u; delivery gate and main science/memory/plan/status/checklist. Raw pixels/truth/per-star arrays stayNERSC. Original144 and75frozen review objects unchanged.
- Validation: actual pilot and source/seed/member artifact checks pass; Python parse/shell syntax and focused project unit discovery run. Next: finish21paired native cases and summarize paired stages; follow existing full-search/C owners, rebuild final common-clock production/geometry, then complete selected evidence and one final anonymous review release. PhysicalPS1 transfer,15pc/broad-sky SF and final human gates remain open.


### 04:30 CST — source-bound C shards accepted; old render attempts preserved

- s20:23Z manifests: **6459/6891 complete +29 zero-valid-gr terminals**, **24335.501543209873 summed R14 owned deg²**,403 fields remaining. All174 registered scan retries accepted,zero uncovered. Eight original scan batches were running; retain their original owners/frozen search policy. These are not final historical/gain areas.
- **61591390_2 COMPLETED/5:51:** exact98 retained modes/34 source groups,98 complete fits,98 verified membership references to67 distinct immutable artifacts. **61470252_6 COMPLETED/11:11:**582 retained modes/328source groups,582complete fits,560distinct membership artifacts. Both pass exact input/config/implementation/whole-source-seed and membership checks, with diagnostics explicitly pending. These are two production-source C shards, not counts of unique physical systems or a new independent discovery experiment.
- After these full-shard proofs, original slow full-render owners61470252_4/5 were requeued once **under the same job IDs** into the verified numerical-first path. Selected996/1097 modes remain unchanged. Old partial tables/images were atomically archived in the corresponding *_full_render_attempt0 directories and old logs copied; no science file was deleted. Both global release jobs retain explicit dependencies on the original internal owners. New source/provenance/evidence acceptance is still required after restart.
- Initial requeuehold4 was disabled with Requeue=0; owner opt-in Requeue=1 succeeded. A site-specific held reason job_requeued_in_held_state then required correcting the narrow archive-transition check; pending/priority0/restart1 was verified before archival and release. Both owners are released, with no technical hold left. Failed attempt and recovery metadata are preserved. These are execution transitions, not astrophysical failures.
- A bounded in-place shared-queue scan resource attempt was rejected by NERSC policy; readback confirms original regular/32CPU/104G resources unchanged. The inspected actual spooled batch uses8workers/12500MiB steps, distinct from the newer on-disk script. Its executed source is preserved. A separate shared scheduling **test-only** request submitted no job; its provisional late estimate was not used to promise a start. Stop this optional resource branch and follow existing regular owners.
- Original75/273pages and blank grades remain preserved. Final common-clock production/area/identity integration, necessary C, final selected saved-membership-bound diagnostics, probability sampling and privacy/page QA remain outstanding. All144 native LS trials and physical PS1 transfer limits are unchanged; no candidate promotion, intermediate human grading or manuscript writing.

- Files: new completed-shard verifier, two accepted C aggregate directories, resource/requeue/failed-transition manifests, original spooled batch source, progress_s and science/memory/plan/status. Validation: verifier parses and passes both actual98/582-mode products; all selected source/seed sets, group counters and membership hashes checked. Next: follow released4/5 and registered regional C; finish remaining403scan fields, then rebuild common-clock production and final geometry.

### 03:50 CST — actual C-rendering equivalence and pending-work activation

- Running-field timestamp proxies show tens of seconds per diagnostic stage: South DELVE shard4 environment-after-candidate median35s/native-image-after-environment29.5s; shard5 medians42.5s/22.5s. These are concurrent file-timestamp phase proxies, not CPU profiles or independent wall-clock totals. Plotting also loads the full raw-template peak table, which C numerical likelihoods do not use.
- **61593937 COMPLETED/5:06:** two existing retained modes on the same actual field were fitted with immediate and deferred diagnostics. All34 common scientific columns, source IDs and probability arrays agree exactly; TS3.3303302030738386 and0.0. The unchanged fit/conversion/membership/rendering function AST audit and point-process source hash accompany the result. Ordered warm-cache elapsed122.156s versus27.492s is a local equivalence/timing pilot, not a full-cohort speedup measurement or extra recovery experiment.
- New R14 C Python processes now defer plots and plot-only raw-peak I/O. The numerical C/selection/mode grids remain unchanged. Provenance records renderer implementation/config hashes and the rendering policy. Deferred rows have image_pending=True, diagnostics_deferred=True, unknown missed-image counts and no generated-image claim. Final selected cases must render from saved verified membership and pass all evidence/privacy/page gates. The general review API and non-R14 defaults retain immediate rendering; explicit LS_SAT_DEFER_C_DIAGNOSTICS=0 requests immediate rendering in the R14 runner.
- Already-running C processes retain their loaded full-render implementation; none was canceled or duplicated. Existing South DELVE array cap2→4 clears the actual two-active/two-waiting task limit. DELVE-extension had only7 visible and all previous original tasks terminal, yet a task-limit reason; cap2→3 allowed reevaluation and7 is now running. Both changes preserve existing owners/resources/science; no scheduler-root-cause or throughput claim. At19:48Z three original C shards run, remaining registered C/413 scan fields are pending under their existing owners. Last terminal scan checkpoint remains r6449+29/6891 with zero uncovered scan retries.
- All144 native/288 matched-policy arms, formal baseline replay, old mask snapshot, original75 and blank grades remain intact. Final production/common-clock union/required C/selected evidence/sampling/anonymity remain gates. No intermediate human review or automatic candidate upgrade.

- Files: review.py optional rendering flag/plot-only I/O; R14 caller/shell defaults and provenance; C_rendering_pilot code/acceptance/activation; resource readbacks; README and science/memory/plan/status. Validation: changed Python parses, shell syntax passes,65 tests pass/2skip, real two-mode Slurm comparison passes, immutable membership and implementation hashes verified. Initial shared-QOS pilot update was guarded out because the job had already started; its original debug allocation completed successfully. Next: follow existing queues, accept exact-source C, then final common-clock production/evidence.

### 03:27 CST — replace unbounded-chain diagnostic with bounded packet test

- Problem: existing5arcmin connected components can span>40arcmin and contain87positions; they cannot be interpreted as one physical object. Added scripts/v14_bounded_review_geometry.py and three focused spherical-geometry/order tests. Actual old aggregate run retains7994source records/7822positions/75frozen identities,6881administrative packets,max13positions,maxspan4.995860arcmin. Existing tables and old diagnostic preserved. No final grouping freeze, random draw, user grade or selected-case key was produced.
- Validation: changed modules parse; three focused tests pass; aggregate SHA/preservation/span checks pass. Next: freeze common-clock final units/strata after all production and required C settle.

### 03:16 CST — complete regional failure-to-owner audit

- Follow-up19:16Z: full regional accounting75 tasks identifies11 failed C attempts; all now have a registered live/completed follow-up (scheduler coverage, not scientific acceptance). Newly confirmed South DELVE original2/3 TIMEOUT are covered by **61592117** (784/632 identical retained seeds,403/406groups,128G/four hours). Both global release jobs wait for it. Regional75-task/11-failure audit has zero uncovered failures. Scan r19:15Z is6449complete+29zero-valid-gr/6891,174scan retries accepted,zero uncovered; summed R14 owned area24330.253906249996deg².413 fields remain, covered by the original pending arrays; outside-extension111 completed1:06:06. Queued work is not a completed final sample.
- Commands: full expanded sacct regional-job list, immutable source/seed preflight, conditional sbatch and release-dependency readback. Files: C_seed_coverage/south_delve_timeout_retry_execution.json and regional_job_followup_20261119q.json; progress_r and status/memory/plan/report. No C mathematics or source-selection change. Next: monitor registered owners and accept exact-source products before final integration.

### 03:10 CST — interim union accepted; physical PS1 transfer constrained

- Search audit q19:02Z: **6447/6891 complete +29 no-valid-gr terminals**, all terminal masks have zero positive valid area; **24329.532515432093 summed R14 owned deg²**. All174 registered scan-retry fields accepted, zero live-covered or uncovered retry gaps. Remaining415 registered fields still require terminal accounting; remaining original outside-census arrays are queued/running. This is not a final historical union or a measured-gain footprint.
- Accepted immutable historical working-mask snapshot:6269 ordinary completed masks, excluding four known controls.720-tile union QA passes: **25181.084427368576deg² all ordinary scans**, **18173.912656795765deg² source-clock-qualified production**. Removed overlap183.555661364906 and138.297860178809deg² respectively. The qualified subset contains4220 records;1734 other completed masks await matching qualified source rosters,313 development/2 regression records remain separately accounted. Zero-peak fields are retained. Exact represented WCS working-cell union is neither continuous native-pixel area nor final production area. Census-boundary ambiguity is8.702298/4.426326deg²; labelled overlapping unions must not be summed as disjoint areas. All6891/common-clock final geometry is still required.
- PS1 conditions61589109 completed and passed four-field acquisition, duplicate/sentinel accounting and12 Jy/AB unit checks:82235 valid stack positions,517 split-primary rows discarded,11 invalid coordinates. Observed m22–23/3–20arcmin source-error g m5 medians are23.059/23.434/23.352 in the three physical backgrounds versus23.989 in the COSMOS local control; r23.383/23.417/23.286 versus23.952, while i is closer. These source-selected formal-noise/seeing distributions are not completeness or independent aperture-noise calibration. Their mismatch prevents unvalidated universal transport of the independent reference response; physical PS1 Pdet and physical LS−PS1 increment remain unaccepted, not zero. Preserve failed duplicate-guard61586412 and coordinate-sentinel61587648 attempts; canonical first-row objID policy retained, corrupted DR2 bestDetection unused. See INDEPENDENT_REFERENCE_AUDIT.md and aggregate acceptance/figure QA.
- C actual terminal failures remain explicit: DELVE-extension6 TIMEOUT registered61590980; smallest OOM-retry2 hit its29minute debug walltime without whole-shard provenance, registered regular128G/four-hour fallback **61591390**,98 identical retained seeds/34groups. Existing61584021 other shards and61585731 remain registered; both global release dependencies include the new fallback. Original partial products remain untouched.21 pending C tasks already have128G/four hours; resource changes do not change discovery/C science. Existing two scan arrays now cap6 rather than3 after actual task-limit evidence; pending Priority is not a failure or measured throughput gain.
- All144 native CCD products/288 legacy matched-policy arms and formal baseline144 replay remain accepted. Formal baseline39 spatial/31 highest-distance-correct/35 retained-correct; legacy matched baseline40/deeper64 is a separate policy experiment. No new physical PS1 claim, radius-only interpretation,50% contour or population inference. Blank matches were absent at the three reused sites/two arms, not288 independent FPR trials.
- Final whole-project human release remains false. Preserve original75/273pages and hashes, blank grades; finish terminal production/common-clock source+area+identity/necessary same-record C, selected images, probability sampling and privacy/page QA before one user review. New identity-bearing context/key/crosswalk artifacts stay private until sealed first-stage responses; prior public exposure of original75 remains flagged. No intermediate grading, automatic candidate promotion or manuscript writing.

- Files: PS1 condition acquisition/summary/config/executed-source archives; area snapshot validator; aggregate results; main science/memory/status/plan/review protocol. Validation: changed modules parse;720-tile validator and four-field summary rerun pass; PNG SHA unchanged. Initial pytest command unavailable (pytest not installed); existing unittest discovery passed62 tests with2 skips. Commands: actual Slurm accounting and manifest audits, strict C retry preflight,720-tile sum/provenance checks, four-field unit/source validation, PNG visual/raster QA. Next: finish existing search/C owners, rebuild common-clock production and final geometry, then construct one final review release.


### 01:42 CST — expanded independent reference and C resource closure

- n17:29Z actual manifests: **6257/6891 complete**,29 zero-valid-gr terminals; **24170.75825424382 summed R14 owned deg²**. Registered retries171 accepted,3 live-covered,0 uncovered. This remains distinct from historical union, candidate clocks and measured-gain area.
- Independent native PS1-image reference experiments completed:61584655→61584300 (24images,0.687282deg²,2792 labelled stars/212 faint blue) and61585005→61585006 (96images,**2.132757deg²,6800 stars/539 faint blue**,275 faint-blue held-out). Expanded actual coverage is smaller than the nominal1.6degree box. All labels, cuts and source-ID fold rules were preserved; this is exploratory same-field validation, not a new-sky holdout.
- Expanded ordinary LS blue PSF proxies g₀23–23.5:193/502 resolved/SED-galaxy labels,52 stellar,257unknown; g₀23.5–24:583/1155galaxy labels,37stellar,535unknown. Never force unknowns into either class or interpret these as all-sky purity.21 estimator cells/5 LS-blue cells have count support; conservative95% per-cell proxy-versus-stellar difference bounds in all five blue cells include zero. No statistically established universal correction is inferred.
- Native HSC observed and corrected LS magnitudes/colours remain distinct. Physical PS1 transfer still fails the full validation gate: label/IR selection, bandpass/error mapping, conditions and compact-system crowding remain limits. Neither isolated-source curves nor their count intervals establish physical LS−PS1 ΔPdet. See [independent audit](docs/INDEPENDENT_REFERENCE_AUDIT.md) and immutable parent/hash manifests.
- Source/partition checks and both full-raster scientific-figure QA passed. Original executed sources are preserved by exact hashes. Native ASCII-reader failure61584237 preceded all image downloads; explicit whitespace parsing/retry succeeded. No primary144 trial or original75 review file was changed.
- North C61579635 both shards complete. South DELVE primary0/1 completed. DELVE-extension actual OOM0/1/2/4 retry61584021 was released early only after verifying terminal failure, immutable source and disjoint field-hash shards. Newly failed3 is registered61585731 (384seeds/116groups). Remaining original5/6 were live and7 was pending at the resource audit; follow their actual terminal states. Global release dependencies include both retries.
- 21 still-pending C tasks now have verified128G/four-hour resources in their existing jobs, following actual18G OOM/90minute-timeout evidence. The initial scontrol128G input syntax was rejected without mutation; numeric131072MiB succeeded and readback confirms128G. No running scientific task was canceled, threshold changed or fit owner duplicated.
- Final production/area/C freeze and one final human-review package remain pending. Original75 records and blank grades are intact. No candidate promotion, interim grading, population inference or manuscript writing.


### 01:18 CST — native-reference coverage parser repair

- Actual61584237 FAILED/20s before image downloads: Astropy ascii guessing cannot parse this StringIO input. Saved official table has the expected whitespace columns and six g/r/i exposure/mask rows at the first fixed position. Changed only the reader to split lines with explicit ascii.basic; actual-schema smoke passes. Failed source preserved at references/run_sources/v14_cosmos_native_coverage_61584237.py.
- Retry61584655 reuses the four fixed sky positions, same products/coverage policy,2CPU16G/debug29min. Existing pending validation61584300 is rebound to its afterok dependency; no duplicate validation owner or scientific selection change. Native WCS sampler smoke passes valid, off-image and non-finite coordinates. The failed strict-census reference run and all original144 results remain unchanged.
- GitHub milestone8a9b80b contains accepted formal144 baseline replay, completed packed113 proof set, m6116/6891 audit and independent-reference acquisition. Raw images/reference rows remainNERSC. One stale SSH/rsync process for a335-byte metadata file was terminated and the identical file synced through the verified reusable connection; no scientific job was interrupted.

### 01:10 CST / 17:10Z previous UTC date — formal replay and reference data

- Manifest m16:58Z: **6116/6891 complete +28 no_usable_gr**, all no-usable masks have zero positive valid area. Summed R14 owned area **24023.278130787032 deg²**; this is not the deduplicated historical union or a measured-gain area.174 registered retry fields:168 accepted,6 live-covered,**zero uncovered**. Do not submit duplicates.
- Packed113 retry61575703 and guard61575704 accepted all113 fields; original held fallback tasks retired only after per-field product checks. Original bulk outside-census scans and regional C continue.
- Formal A-baseline same-catalogue replay61579269 **COMPLETED/51:52**; statistics61582141 **COMPLETED/35s** and accepted all144. Spatial39/144, highest-DM correct31/144, retained-correct35/144; selected members1170 unchanged. C was not replayed. Original matched-budget baseline40/deeper64 remains a separate experiment. Never compare formal39 directly with matched-deeper64 as a depth effect.
- Initial statistics61580560 failed because the compact summary lacks model_sha256; corrected the metadata-only validator to verify the accepted raw blind CSVs and their parent hashes. No native realization or scan was repeated for this repair.
- Independent COSMOS2020 Farmer v2.2/DR4.1.1 download61582406 completed and checksum/CRC/schema passed:964506 source rows,198942 observed-HSC-g17–25.5 extracted rows remain exclusively on NERSC. PS1 DR2 nine-cone acquisition61582407 completed. Raw Phase3 coordinate aliases ALPHA_J2000/DELTA_J2000 are explicitly normalized; first alias-read failure61582112 is preserved.
- First reference test61583502 completed, but the common LS/census-PS1 mask leaves only0.00118634 deg²,29 reference positions,2 morphology+SED stars and0 faint-blue stars; **no supported validation bins**. This is not a PS1 calibration or evidence that the full deep reference lacks stars. A compute-node mask diagnostic is investigating the lost denominator before any response use. No physical PS1 transfer or system-level LS−PS1 gain is accepted.
- North C61579635 shard2 completed; shard0 was still running at17:03Z. Area repair61579696 completed first12 shards; remaining12/collector61579698 were live/pending. These are not final provenance/area closure.
- Original75 review files/identities/hash records unchanged; all human grades remain blank. Final release is deferred until terminal production, common-clock union/identity/C, complete evidence, probability sampling and anonymous/page QA pass. No interim user grading, new-system promotion or manuscript writing.


## 2026-11-19

### 15:40Z — accepted near-threshold stamp test, angular context and manifest retries

- Search checkpoint k15:09:02Z:5753/6891 complete,25 no_usable_gr (all have zero valid area),23363.88337770061 summed R14 owned deg². This is neither final historical union nor measured-gain area. All11 newly uncovered fields have explicit44G Slurm oom_kill logs; submitted128G/120000M retry61579459, extended pending regional summary dependencies, no detector change.
- Actual North C61470250 shards0/2 TIMEOUT at90min; other six completed. Exact-source preflight finds738/936 missing selected seeds (184/234 groups). Retry61579635 runs only0/2 with four-hour limits and strict completed-source exclusion. Both pending global release jobs now wait for it. Do not call the North C cohort complete before those proofs.
- Geometry root cause confirmed on real tiles26/73: valid mixed polygon/zero-area-line GeometryCollections trigger GEOS dimension assertions. New polygon-only overlay adapter uses no snapping/rounding and leaves masks, vector caches, registration and original successes untouched. Pilot61579408 completed3:26: tile1 matches original exactly, failing26/73 succeed. Repair61579696 waits for original array; separate collect61579698 remains pending. Original6269-mask vector/index proofs retained.
- Near-threshold30pc guard61579773→61579774→61579782 COMPLETED and accepted. Unique mixed-background bright draw34, realizedVproxy−3.54855:267→278 rendered/exposed members,324 magnitude-eligible,46 still outside. Baseline recovery1/3→2/3, deeper3/3→3/3. Baseline selected counts[16,19,18]→[18,20,20]; deeper[28,24,28]→[29,27,32]. Original control counts exactly reproduce the144-table. Shared source photon seed does not guarantee identical inner pixel noise after additions. **Stamp truncation can change a boundary outcome**; one deliberately selected population cannot correct the144 recovery curve. Original tables unchanged.
- Member-origin follow-up61581071 COMPLETED/1:02: all original baseline selected members survive; extra2/1/2selected are added outer stars. True rendered/exposed V-proxy light19.20587→23.56514, against full26.26746 and eligible24.45771. This supports direct added-member information, while one realization/noise coupling cannot identify a population bias. New aggregate-only helper leaves all accepted inputs and raw members unchanged.
- Integrated context job61580295 COMPLETED54s: retain angular30arcmin known-position context separately from distance-compatible known-system matching, plus environment/SGA flags.7994 records,7822 positions,75 frozen identities and every old numerical column/row unchanged.511 records have angular known-position context. Large5arcmin connected components can span>40arcmin, so they are not physical objects or final review units. Source hashes checked before/after aggregation.
- Formal baseline replay61579269 remains running; accepted-policy statistics61580560 awaits it. Prospective anonymous audit keys now explicitly ignored/private until actual responses are sealed; original75 prior exposure and administrative records remain unchanged. No user grades, final sample freeze, anonymous draw or new-system promotion.
- Validation: new modules parse; real overlay pilot, native controls and integrated metadata checks passed. Completed aggregates synced locally; raw pixels/truth/member arrays stayNERSC. Next finish live replay/area/search/C, reconcile common-clock production, and only then assemble one final human release.


### 15:10Z — Complete144 matched-budget CCD measurements; register production-policy replay

- Native owner61572579 and guarded handoff completed all144 frozen native products. Three disjoint measurement workers in61576217 completed288 LS arms/6048 stage rows; full acceptance14:27Z verifies shared populations, source hashes and monotonic true-light stage bookkeeping. Original nine proofs remain unchanged. Serial pending measurement/acceptance gates were retired only after producer proof validation.
- Matched-budget spatial recovery baseline40/144, deeper64/144; highest-distance correct32/144 versus52/144, retained-correct-mode38/144 versus60/144. Available members1170/1944. There are48 unique populations shared across three skies, not144 independent draws. Paired spatial difference+0.1667, exploratory background/shared-block bootstrap95%[0.0347,0.2917]; conservative fixed-background finite-MC bounds include zero. Physical PS1 response is still unvalidated.
- Found a scientific policy mismatch: this frozen experiment uses mu16.5–21, radii0.5–4 and cuts5.7891/6.0289; formal South PS1 A uses main<=20.75, radii0.5–16 and baselinecut6.137901. Preserve old results. New same-catalogue replay scans the full ordinary grid,100arcmin buffer and original production mask/cut, without extra PS1 catalogue mask or borrowed C. Pilot61577474 completed all18 first-six checks; full144 replay61579269 submitted, not complete. Cache binds native/blank/truth/mask/registration hashes.
- Native blank versus released selected-source agreement is47/49,82/85,57/59 in the three splice circles; high-SNR median gr offsets are below0.001mag. This is same-data consistency, not independent faint-star truth. Target−1.5 has baseline0/72 and deeper6/72. Bright compact3pc new-match and PSF loss precede CMD filtering; varying realized IMF light prevents a causal radius-only claim.
- Statistics61574814 and plot QA61578492 completed. Numerical paired table is byte-identical after plot/layout QA. Reproducible per-cell/bright-neighbour diagnostics added. Local62tests pass,2skip; new replay runner syntax checks pass. Raw pixels/per-source arrays remainNERSC.
- Actual geometry vectors61574867 all32 and index61574868 complete; tile array61574869 has GEOS overlay failures, so area collect61574870 is not certified. Diagnostic61579303 isolates failed polygon overlays; successful products retained. Four OOM retries61575366 all completed. Packed113 retry chain remains active.
- Resource handoff61577933 failed before reading scientific data: launch was attempted after an installer rejected a running pilot. Original pilot was unaffected. Dependent launch now requires explicit prior success; full replay uses a simple separate registered batch, with no takeover.
- Next: finish actual formal replay, repair only failed area operations with measured numerical QA, reconcile latest search/retry manifests and source-qualified production/C, then final evidence/anonymity/page QA. Final75release unchanged; user review deferred until the whole production sample converges.

- Follow-up: native reference denominator diagnosis61583938 identifies census FOOT128, not absent LS exposure. Native PS1 exposure/mask acquisition61584237→external validation61584300 is registered separately; no production-mask change. South DELVE-extension C OOM0/1/2/4 registered61584021 (128G), global release dependencies extended. North61579635 both shards now COMPLETED.62 local tests pass,2skip; changed Python modules parse.

### Complete-seed provenance, actual union validation and resource retry evidence

- Search checkpoint j (13:24:48Z): **4948/6891 complete**,20 no_usable,**21309.497847222217 owned deg²**. Original seven-background56-trial experiment remains complete; the new144-repeat product/measurement clocks are separate. Four newly uncovered fields have explicit44G science-step OOM logs; registered **61575366** retries with128G allocation/120000M step, unchanged detector/configuration. Do not confuse resource failure with no coverage, or completed-step RSS with an allocation-wide safe memory bound.
- Strict catalogue **61573608 COMPLETED/20:32** and independent exact-seed/proof audit **61574874 COMPLETED/1:17**:7994 qualified records/7822 provisional positions;2924 records have **all7140 original retained seeds** complete.5070 records/9968 seeds are not attempted, retained honestly. These include work still covered by scheduled regional C and historical low-priority records; the final review selection and evidence/membership QA are not certified. All75 frozen identities/blank user grades remain.
- Direct versus tiled real32-mask union **61574703 COMPLETED/5:03** agrees to<1e−12deg². Global interim snapshot registers6269 actual ordinary masks: **61574867 vectors →61574868 index →61574869 tiles →61574870 collect**. It is not the final source/area freeze or a gain footprint. Per-tile intermediates stayNERSC; publish aggregate areas, immutable inventory and hashes.
- Packed retry pilot **61575067_0 COMPLETED/6:11**,8/8 field manifests/rasters/peaks verified; measured science-step RSS15.22GiB. Old corresponding held tasks were superseded only after real products passed. Initial guard submission hit the debug submit limit; regular guard61575080 was installed, then retired after the successful metadata finish. Remaining113 original pending quota-recovery fields are registered in **61575703** (8 fields/task,four workers) with guard **61575704**; preserve the old individual holds as per-field fallback. No new truth, grid or discovery threshold.
- Native repeat checkpoint13:37:15Z:133/144 product proofs, still only9 accepted full two-arm blind trials. Existing61568456→61568539→statistics61574814 chain is preserved. The three background measurements can now run independently with `v14_repeat.sh measure_site <field>` only after all144 native proofs; no scientific estimator changes. An additional shared-interactive request was rejected by the actual two-submit limit; another project occupies the other slot and must not be touched. No new measurement owner was acquired or original measurement held at this checkpoint.
- Analysis design `configs/v14_repeat/analysis.yaml` freezes shared-block/background paired resampling plus conditional exact Monte Carlo intervals. Identical shared populations across three skies must not triple the sample size; zero discordances retain nonzero finite-sample uncertainty.62 unittests pass,2 skipped. True V-proxy flux-stage bookkeeping is diagnostic only and awaits real full-grid acceptance; never replace it with fitted-flux accuracy or physical PS1 completeness.
- The source-tagged comparison ledger records DES/PS1 historical masked areas and compact recovery precedents; Tan's compact AppendixA and1–100pc image AppendixB already cover related physics. Current grid has no15pc node, two target V proxies and varying realized light. Do not manufacture continuous completeness contours, new-area claims or population constraints. Independent faint-blue PS1 validation and30pc near-threshold truncation sensitivity remain outstanding.

**User review stays deferred until the full eligible production sample, exact area/identity reconciliation, required same-record C and all evidence/anonymity/page QA converge. Preserve release_v2; no intermediate grading or manuscript writing.**


### Search, C binding, image limits and mask-union pilot

- Actual audit i: **4469/6891 complete**, **18 no_usable_gr**, **20145.297210648143 owned deg²**. This is the R14 registered-mask sum, not the historical union, previously unexplored sky or physically validated gain area. Seven newly terminal, uncovered fields are registered once as **61574390**; pending regional summaries 61470263/61470265 retain all previous dependencies and now include this retry.
- Remaining CCD native work runs on owned **61572579**, one Slurm step/four disjoint CPU workers. `repeat_full/native_progress.json` is the dated product-only count; only the original nine trials currently have accepted two-arm blind measurements. Original pending array 61568439 is deliberately held while the owned job processes the same registered tasks. Guard **61572628** either rebinds existing full measurement61568456 after all144 proofs, or releases the original fallback; do not submit duplicate native tasks. A first nested-step allocation serialized and was retired after preserving its one completed product; no science draws changed.
- **30pc guard61571822 / acceptance61574388** completed. One shared bright draw (realized V proxy −3.770) across three backgrounds, original260→extended274 of300 magnitude-eligible stars;26 still outside. Baseline selected totals61→64, deeper96→98; all six paired arm cases remain detected. This is a ceiling-case stage check, **not a measurement of near-threshold truncation bias**. The primary144 and initial-nine files remain unchanged.
- Independent CFHT-r shape audit **61572239 COMPLETED/40s**: faint-blue held-out reference counts9/10 at backgrounds2/3, but only0/1 have adequate independent point-shape support. The r images cannot validate PS1 response for the target faint blue sequence. Do not lower shape SNR or interpret brightness-conditioned PS1 selection as a measured contamination correction; physical PS1 Pdet/ΔP stays unvalidated.
- Restored missing original historical policy/zero-peak field ledgers by exact source hashes. The interim registry now contains7994 qualified records/7822 provisional positions, all75 identities preserved. **These counts predate the new strict legacy-C refresh61573608**, which is running. Legacy C now needs exact same-source input seed sets plus row-level discovery/position/DM/scale binding; unbound fits remain contextual, never certify production. Available C is still not all-required-seed completeness.
- **61572250 COMPLETED/19s** independently rechecked all75/226 frozen membership modes into a new namespace, using the original frozen proofs. Release_v2 and its source/hash files were not modified. Native-validation reruns now verify existing hashes without rewriting accepted initial proofs;58 unittests pass,2 skipped.
- Actual mask-union pilot **61573759 COMPLETED/3:52**: in the registered8°×8° window, represented qualified-cell union35.5856133406 deg² versus summed source pieces38.8133192874; all ordinary scanned masks52.9569565814 versus62.8946453078. This confirms overlap must be removed geometrically. Exact union is over the original WCS-derived working cells (usually5″), with source area reproduction, RA seam/pole clipping and explicit census-label ambiguity. It is a bounded technical/science-area pilot, **not full-project area**. Pilot inventory/code are archived by SHA before inventory refresh.

**Continue:** finish live search/native/C chains, complete all144 blind measurements and calibrated paired uncertainty, compute full historical mask union from source-qualified records, then define final independent review units and complete evidence/anonymity/page QA. Preserve the first75 and blank grades. No intermediate user review, unsupported physical gain, population inference or manuscript writing.


### Prevent cross-pass C membership cache overwrite

- Observed source of earlier integrity repairs: legacy scratch membership filenames encode field/depth/rank and can be reused by another C pass. Fixed `src/ls_satsearch/review.py`: each new fitted row records a portable content-addressed membership path/SHA before atomically updating the compatibility cache. No likelihood, seed, member selection or score changes.
- Integrity/evidence readers prefer the bound artifact; rerunning old-75 integrity reuses its existing frozen copy only when shortlist, case table and frozen-file hashes match. Preserve original release_v2 and all its hashes.
- Actual Slurm61572142 COMPLETED/0:0/54s: first ordinary group from previously completed field, both retained modes, same numerical TS/richness/radius/DM/top3 as prior result; new saved arrays reconstruct TS7.374675368021553 and11.242710807950637. Public `results/v14/membership_validation/acceptance.json`; per-source arrays stayNERSC. This is a storage validation, not new discovery or independent evidence.
- Regression reproduces two successive same-rank writes and verifies the old row still resolves its own array; corrupted artifacts are refused. py_compile plus56unittests pass (2skipped). Next: adopt artifact fields in final all-project C/evidence QA and require explicit proof for legacy fits.


### Interim production integration, independent CFHT images and real faint-light guard

- Slurm 61568667 COMPLETED/0:0/43:15; synchronized explicit aggregate-only directories and 100 source/policy paths. Actual registry input hashes all match locally. R14: 6708/6660/1032 records/associations/successful eligible C; all historical qualified sources:7833 records,7665 provisional positions,1671 available successful same-record C; new `v14_integrated_ledger.py` verifies all75 frozen identities and leaves user grades/final gates blank.
- h audit 10:55:08Z:3977 complete,15 no_usable,17871.851998456787 owned deg². Six uncovered terminal gaps submitted as61571922; registry SHA saved and61470263/61470265 dependencies extended, preserving prior live retries. Existing131 retries remain covered61568908.
- CADC local/NERSC probes both return38 metadata rows, not38 independent exposures; no standardg. Downloaded4 CFHT u/r parent artifacts toSCRATCH, exact size/MD5/SHA. First61571304 failed on unsupportedu; fix retains validr,61571692 successful21s: r23.509ap5,93.6%core, u0%core. Originalrawdownloads reused, no L1/L2.
- CFHT physical-background coverage probe61571768 and alternate measurement61571902 completed. Firstsite2stack invalid; firstsite3partial. Alternate2/3cores100%,r23.558/24.025,stamp87.6%/78.2%; no claim these are full PS1 truth. Scripts/artifact manifests preserve exact products and failures.
- Faint-light native61571451 completedpixels but analysis failed duplicate latentID kwargs. Fix dictionary merge;61571693 completed1:56 without repeatingnative. Same311 response stars +5703 faint pixel sources: baseline hard1vs1,deeper3vs4; neither recovered. Control reproducesinitial1/4. Record selected-single-case scope, no primary144 changes.
- Registered30pc finite-radius guard61571822, same original latent4 across3backgrounds, same1536pxframe/blank and3.1′ replacement for both variants; extends only previously truncated magnitude-eligible members. Remainingtails explicit, no independent-population claim.
- Euclid C61570645_282 completed sixgroups/ninefits; code keeps first-group correct-mode metric and adds any-spatial-group diagnostic. `v13_native.py/.sh` original physical engine unchanged.
- Real4 dispatched remaining-arraytasks completed2:32–4:29 with measuredRSS<7GiB; pending throttle61568439 raised2→4,resources/seeds unchanged. Nativeproof count34/144, stillonlynine two-arm blind trials; full61568456→61568539 waitsallnative.
- Validation: py_compile changedscripts; focused2unittests pass; fullunittest discover55 pass (2skip). Initialpytest invocation unavailable inprojectvenv, corrected torepositoryunittest. Registry+catalogue actual source hashes/7833 mode counts/75identity coordinates all validated; no new usergrades. Next: finishlivework and30pcguard, inspect independent r morphology only within measured support, exacthistoricalarea/requiredC/finalreview gates remain.


### PS1 参考敏感性与图像模拟范围的真实诊断

- 61569134 COMPLETED/0:0/51s：三个 CCD 背景周围20′，保持 source-ID train/heldout；实测普通 PSF、较严形态 PSF、Gaia标签和非PSF对照的 gr/i/形态联合响应。暗端22.5≤g0<24 的普通 PSF 留出率为141/590、604/1376、316/814；共同支持的星等/颜色分箱重加权后，较严形态组高2.68、2.64、1.90个百分点。嵌套组差异不是独立样本显著性或已识别的污染率。
- 同暗端 Gaia 标签38/40/56参考全在g-r≥0.8，不能校准目标蓝主序；非PSF对照选中7.3–9.7%也不等于真实星系误分率。保留条件范围，不填物理PS1 Pdet/ΔP。
- 原48星族重放还给出：空间截断前，生成星等阈值仅表示完整IMF V proxy光的68.0–94.1%（遗漏中位14.68%）。此值不等于恢复偏差，也不据此改目标光度或重写144试验。需有限图像对照评估未渲染暗光与30pc截断。
- 核对Tan附录A/B和Euclid一手资料。Tan已测紧致对象、图像注入含未分辨暗光，不能把使用现成方法/紧致搜索本身称新意。Euclid2026-11表中三银河晕系统补入独立已知环境CSV，保留半长轴和派生圆化半径；原18 benchmark不变。
- 实际源表发现3条生产来源组与Ursa Minor II/Euclid UFSS DR1 1在0.81–1.29′内并有宽DM相容模式；最高DM有20.25/17.25，不能说距离都准确或算3个新候选。新已知对象后验环境关联尚无本轮C结果，已提交61570645，单普通字段的6组/9模式盲参考C复核，不向C传已知中心/距离。

### 新轮次：全区收尾、完整物理重复与一次最终人工审查

- 更新 g 审计：3462/6891 complete，10 no_usable，15451.31413001543 owned deg²；发现 131 个新终态未覆盖场。抽查南 DELVE/DES 日志证实 Errno122 写峰表失败；按冻结 manifest 提交 61568908（131×单场，56G/4CPU，%4），已登记 SHA，五个待运行区域汇总依赖增加该补跑。DES 原汇总已完成，另接补跑后刷新与独立命名空间 C，复用完全相同来源/种子且已完成的 C，避免重复计算。
- 新一轮完整 unittest discover 实际 54 项通过、2 项跳过（C 模式复用进一步要求模式表存在且数量与 summary 一致，定向测试通过）；没有宣称未执行的全量物理结果。当前 native 新增三次验收，合计 12/144 原生产品；仍只有原九次/18 arm 完整盲扫测量。
- 明确 final_review_protocol：首批 75 确定纳入、原 35 的非均匀抽样不能追认概率样本；最终独立审查单元/区域分数层在抽样前冻结，种子487241，层内无放回 n/N、不得事后因距离删样，匿名包独立完整 QA 后一次交付。

- 后续实测：61568571/0:0/19s 核验 144 prepared truth、48 共享星族，3/10/30 pc 截断为 3/3004、65/3073、445/3050 个星等合格潜在成员；不是完整 IMF 分母，也不是恢复损失。61568538 首试缺 LS_DR11_ROOT，在科学执行前退出，修复环境后重跑成功。
- HOME 存储修复完成：缓存 593 MiB 可逆迁移；408 份已完成北区峰表 SHA 一致后原路径替换软链，释放 3,792,210,864 bytes，quota 降至 36.23/40 GiB。新 R14 大峰表直接写已有 scratch work 后原子发布逻辑路径；13 项存储/C 溯源/生产资格/CCD 测试通过。
- 剩余真实 CCD 已开始：61568227/nid200004 覆盖任务 0–23，61568439 正式数组 24–134%2；61568456 afterok 两者执行全量测量，61568539 后续全量聚合验收。保留初九表，完整新表写 v14_repeat_full。CMD 真值距离仅用于事后成员损失诊断，不输入盲扫/C 起点；每行加入共享 latent/repetition ID。资源/提交不能当作完成。
- 历史生产 registry 首次在 NERSC 实查 57 张候选源表、6739 个合格来源记录（旧候选时钟）；区分开发、替代预算/距离与跟进索引，逐表绑定冻结策略 SHA。不宣称独立天空组/全量 C 或最终面积并集。生产刷新 61568667 已提交。C 分片新增来源与完整种子集匹配，来源不明的独立 follow-up 包保留原台账，不再凭组名认证生产记录。

- 原生 read_thread 完整读取 GPT Pro 437262c6（5600 字）与 e67e6ee2；新要求优先于此前立即审查建议。新持续 goal 已创建；仅在全正式样本/C/图像/匿名和页面 QA 收敛后一次正式人工判读。
- 实际 manifest f：3296/6891 complete，9 no_usable_gr，14536.704411651232 owned deg²；15 个 retry 请求中 8 已接受、7 活跃覆盖、0 未覆盖，不重复提交。候选快照时钟仍旧，不能由面积更新声称候选完备。
- v14_repeat.py/.sh 登记余下 135 次原冻结输入，phase-major 跨三背景，和首批九次不重叠；不重新生成星族。7 项聚焦测试、py_compile、bash -n 通过；NERSC 135 份原始 truth 存在且无先前已验收余下任务。
- 保留 release_v2 全部字节，增加 final_delivery_status 作为新交付政策；归档六个原始候选源表及 SHA，保护首批 75 的筛选身份不受新区域汇总影响。更新 PLAN/主线/STATUS/DECISIONS/评审清单与入口。
- HOME showquota 40.32/40 GiB，rsync 遇 Disk quota exceeded；正在将已查明的 593 MiB pip 下载缓存可逆迁至个人 scratch，不删科研产物。自有 CPU allocation 61568227/nid200004 有效；科学任务待代码同步核验后开始。
- 未完成：全区生产历史合并/精确面积并集、完整 144 测量、PS1 物理响应及不确定度、30 pc 截断效应和最终审查包。提交任务不算完成。

### 首批九个真实 CCD 实现完成并验收

- 继续 65c60de，恢复 clean main/远端一致状态和活跃 compute 81979；前轮是实质 progress。原先保留的 CCD 数组均为 JobHeldUser/Dependency，未重复提交。第 5–8 个分片继续真实运行，随后 CCD_INITIAL_NINE_COMPLETE、CCD_MEASUREMENT_COMPLETE、PIPELINE_EXIT=0。
- 新增 v14_repeat_accept.py：防 allow_partial 成功被误当完整批次，核对 3 背景/9 试验/18 arm 唯一集、378 阶段行、物理参数/共享星族、注册空白、原生目录 SHA 与选星计数。3 个缺失/重复 arm 和越界计数测试通过，py_compile 通过；计算节点实际验收返回 0。
- 实测基线/加深位置恢复 5/9、6/9；保留正确距离模式 5/9、6/9；最高模式正确均 5/9，空白对照均未在真值处检出。硬切选注入成员合计 103/175。初批为每半径一个共享星族实现，跨三固定背景重复；不是 9 个独立星族，不做显著性检验或选择函数结论。
- 3/10/30 pc 的实现 V proxy 分别 −2.4023/−2.7519/−3.7700，与固定目标 −3 有较大随机差异。3 pc 样本仅 1–3/4–6 个可用成员并未恢复，但半径/星族光度涨落混杂，不能据此拟合纯半径边界。完整 144 和真实 PS1 物理响应尚未完成。
- 验收后才取消原 61556314、61556315 和不再需要的退出 guard 61562541，ledger hold 数组为空。正常 exit 后，61562188 和 .0 均 COMPLETED/0:0；分配 1:50:54，主 step 8 CPU、最大 RSS 38158512K。8 个新原生运行 185.5–385.2 s，原 smoke 只复用不计新运行。实际回读六个 bulk Nice 全为 0。
- 原生、阶段、盲测量与验收聚合均保存 HOME 并白名单同步，本地没有逐源表或 FITS。时间收集辅助命令首次因 SSH 内单引号导致 Python SyntaxError，修正双引号后收集通过，不影响科学进程；没有重跑 CCD。
- 下一步：同步并提交首批验收、科学边界与目标完成审计；用户继续填独立审查表，之后封存匿名判断。后续按原冻结网格运行剩余 135 与 PS1 校准，不依初批有利与否更改参数。

### 正式 75 位置审查资料技术验收

- C/环境/实测补页在自有 61562188 上全部完成；全概率核验 75 位置/226 模式通过。资料白名单同步本地，全部 C 表 SHA 与固定 proof 一致，所有 226 模式切图无 image_pending。
- 初版组装优先 202 页＋匿名 71 页。全页 Poppler/23 联系图与 150 dpi 放大检查发现条件页 crop_top=.07 裁掉 g 深度/seeing 标题。去掉该裁切；原版及哈希留 ignored work，正式版本为 release_v2。233 页逐像素相同、仅 40 条件页改变；新 17 优先联系图和 8 高分辨率代表页已实际查看，匿名六联系图与已检查版本字节一致。
- release_v2 material/ready 标志均 true。ZIP CRC/73 条目/70 PNG 无元数据且像素与源图一致；全部 PDF/source hash 通过，40＋35 回答行全部空白。没有科学分级、匿名封存、身份揭示或最终后随名单。
- 原 6 个待运行复核父作业核实 PENDING 后由等价冻结产物替代并取消，未伪称其 COMPLETED；bulk Nice 原值已恢复。61562541 退出回退只保留原 CCD hold。现实际串行初批 CCD 已到索引 4，0–3 通过产品验收（含 1 个复用），盲测量尚未完成。完整 144/物理 PS1 校准仍未完成，持续目标保持 active。
- PDF 定向 6 测试通过、py_compile/bash -n/diff 检查通过。旧含绝对坐标的 blinded_audit.csv 不再作为匿名入口；保留技术验收/复现说明。完整调查新 e 时钟仍 3151 完成/8 空场/13626.117035 owned deg²，6 retry 验收/9 live-covered/0 uncovered；未提交重复补跑。
- NERSC HOME 正式副本的两个 PDF/ZIP/编译源及 903 个源项哈希全部通过；首版原件字节保留。归档首次因父目录不存在失败，改 parents=True 后重试通过，未影响数据或计算。ASCII85 PDF 被 Git 当文本检查空白，新增 PDF/ZIP binary 属性，不改 PDF 字节。
- 下一步：发布并同步已验收版本；继续初批 CCD 与测量，失败按 manifest/活跃覆盖处理。等待用户真实填写并封存匿名判读，再合并科学意见。

### 全部 C 复核与 226 模式完整性验收

- 61562188 / nid200010 内四个原冻结分片全部返回 C_SHARD_COMPLETE，随后 ALL_C_SHARDS_COMPLETE；75/75 位置的 C 表及全部原始诊断图完整。
- 原命令 v14_review_integrity.sh 在计算节点完成：75 位置、226 模式，概率数目/唯一 ID/归一化与重建 TS 全通过；固定数组留 scratch，聚合 proof 已同步。v14_shortlist_context.sh 完成发现与拟合中心环境记录；统一补页和正式 PDF 正在同一分配实际生成，尚不开放人工审查。
- 原 CCD 61556314 九任务再次确认全 PENDING 后加入退出回退账本并 hold；尚未启动物理 CCD 接管，不计新实现。重新读取原生对话，最新仍为 46d21aad，无后续新增要求。
- 运行完整 unittest：46 项、44 通过、2 可选 PDF 环境跳过；两个新 hold 回退测试已实际通过。原始星表、图像 FITS 和成员数组未同步本地。
- 下一步：完成 75 补页、PDF/匿名 ZIP 与全页 QA；在剩余自有分配串行执行首批登记 CCD，验证后再退役对应旧排队步骤，并恢复 bulk Nice。

### 获得本项目独立 CPU 分配并实际启动 C 接管

- 原队列持续等待；核查 shared CPU 分区实际有 idle/mix 资源，未使用其他项目的分配。以 salloc --immediate=30 -A desi -N1 -n1 -c8 -C cpu -q shared_interactive --mem=64G -t03:00:00，并通过 srun 启动计算节点 shell，实际获批 61562188 / nid200010。节点内回读 SLURM_JOB_ID=61562188、CPUS_PER_TASK=8；sacct RUNNING，sstat 已有实际 CPU 和约 6 GB RSS。
- 先登记 afterany 61562188 的独立回退 61562541，再确认原 61556312 四任务均 PENDING，hold 并逐项回读 JobHeldUser，防止重复执行。原数组保留，失败时仅释放记录中的 pending user holds；运行或普通排队任务不触碰。两项回退测试通过。ledger 在 ignored logs/v14-interactive-handoff.json。
- 在自己新计算分配内执行原脚本四个冻结分片，未改变任何科学输入、种子、距离或切选。C_SHARD_START 0 已输出，日志重定向 NERSC 私有 logs/shared-61562188-C-*.log；真实文件检查当前完整 C/图像包 52/75（原 33 加 19 个；06:47 UTC 元数据验收），不是正式全材料验收。
- 停止只监测旧队列的 observer session 15282；实际 compute 会话为 81979，句柄 locator 存 ignored logs/review_compute_handle.json。活 shell 不等于科学程序仍运行，必须结合完成标记、产物、sstat/accounting。新实际分配尚未完成；旧依赖链保留作回退，只有等价冻结产物核验成功后才取消被替代待运行步骤。
- 下一步：完成四个 C 分片；在该分配内按原命令做全模式 integrity、环境、补页和组装，再实际全页 QA/同步。CCD 原数组仍独立排队；若接管它，须先确认其仍 PENDING 并加入已登记回退账本，不能并行重复生成同一物理实现。

### 原作业回填时间窗调整

- 当前 goal 前轮为 verified wait；原 C/CCD 句柄均 live PENDING，没有失败或新增结果。调度器 sdiag 仍约每分钟 5 个主循环；不是将观察超时视为任务停止。
- 依据冻结表扣除 33 个已复用包，四个 C 分片实际为 21/34/15/26 模式、8/14/7/12 个天区；同配置 5 模式 smoke 已实测 92 秒，CCD 单实现 174 秒。原请求 C 2h、CCD 80min 偏宽，允许较短 backfill 窗口有实际资源依据。
- 官方网页请求超时；读取 NERSC 安装的 man sbatch/scontrol 核实 TimeMin 语义。远端没有 rg，改用 grep。对仍全 PENDING 的原数组 61556312/61556314 设 TimeMin=45/20 分钟；scontrol 回读确认最长请求仍 2h/80min，CPU、内存、种子、输入和科学配置未变。实际分配时限可能被 Slurm 缩短；没有把此操作计作启动或完成。
- 参数实录保存 priority_execution/backfill_time_min.json。未创建重复科学作业；若实际 TIMEOUT，按完成产物与活跃覆盖继续定位补跑。后续不继续无依据调度调参，等待原作业并核查真实状态/产物。

### 持续目标：真实补跑验收与逐模式成员绑定

- 以 20282cd 清洁工作树继续；目标未完成。明确核查活跃 C/CCD/材料链，均为 live PENDING，没有将排队当终止或复制任务。61554330_0 COMPLETED 17:55、61469851_19 COMPLETED 13:33；新 d 审计 3151 完成/8 空场/13626.117035108022 owned deg²，6 retry 验收、9 live-covered、0 uncovered。
- 检查 C 实现确认 membership 用全局 field/depth/rank 路径，文件存在不足以证明匹配所用 C 行。新增 v14_review_integrity：实际 NPZ 的计数、唯一 ID、概率归一化与拟合 richness×integral、重建 TS 均需匹配；只做输出一致性，不优化新模型。验证后原始数组固定到 scratch 的 shortlist-hash/case/seed+hash 路径，逐源数据不回本地。
- 61559482 真实原型完成 37 秒，P001 5 模式＋B001 1 模式全部通过，TS 重建误差在约 1e-13；保存聚合 proof，原数组留 NERSC。61559510 全验证已提交，等待 C；证据61558007改读固定源并依赖验证，组装61558755也依赖验证。包含已完成旧 smoke 的更新被 Slurm 拒为 dependency problem；去掉已满足旧项、仅保留活跃任务后成功。
- 全验证版本新增 CSV→JSON 哈希绑定；原型执行源另存 references/run_sources/v14_review_integrity_61559482.py，并与实际作业记录的源码 SHA256 完全比对通过，保留版本差异的可复现性。
- 修补恢复链：C 失败立即恢复 bulk Nice，C 成功登记 afterany integrity guard；验证失败恢复，成功再登记 afterany evidence 恢复。新增失败分支回归，不改变科学切选/种子/搜索器。实际恢复尚未发生，继续核查。
- PDF 发布额外核对冻结列表/模式/计划 hash、全部模式 PNG decode/CRC/hash、补页数组 hash 与全模式 proof 一致。保留材料计数与全体验收分离，原型不是全 cohort pass；没有填写人的等级。
- 原型实际显示外层坐标可能被误读为拟合中心；明确标注 discovery/C 两种坐标，完整模式表增加每个 C 的 RA/Dec。用真实 P001/B001 proof 只在 ignored layout 原型里做局部版面检查，P001 新坐标标题和 11 列模式表均经 Poppler 栅格查看，正式 75 门槛未放宽。空间页新增核心/背景环边界，待全材料任务实际重绘与最终 QA。
- 两项成员一致性测试通过；bundle PDF 六项测试通过；完整科学测试 44 项中 42 passed/2 optional PDF skips。后续运行 Python 编译、shell 与 diff 检查。下一步仍按登记链跟进全 C、完整补页/环境、组装和全页 QA，同时继续初批 CCD。

### 完整人工审查包准备与队列优先级

- 从 c1c0524 清洁 main 开始；status/branch/fetch/15 历史、WORKLOG、PLAN 和规则已恢复。原生工具完整读取 46d21aad（5,020 字符，4 轮，无后页）。用户等完整材料后亲自审核；不替用户写新等级/判断。已建立持续目标，未以排队或部分包为完成。
- 使用 PDF skill 和 bundled workspace runtime。新增 v14_review_evidence、v14_review_pdf、v14_review_seal 与定向测试；review.image_cutouts 增加显式匿名标签，默认原调用行为不变。补页从真实保存 membership、选中测光与原生共加图读取：边缘误差含共享 g 协方差说明，核心/等几何背景、成员标记、半光轮廓、质量统计或匿名掩膜。没有正概率成员时明确只画实际中心图。
- 61557934 完成 B001 实测原型（26s）；61558097 完成 P001/B001 双版式重绘（48s）。哈希绑定 C 表、成员文件、配置和绘图源代码；原始成员/星表仍留 NERSC。61558007 是等待 61556312 和 smoke 成功的全 75 对象证据任务，61556642 随 C 更新拟合中心环境。提交不计完成。
- PDF 正式发布默认检查全部登记 seed、C 完成、原始各模式图、实测补页和发现/拟合中心环境；不齐拒绝发布。优先包与匿名 phase1 分离，匿名 ZIP 不含身份键/环境/分数/绝对坐标/先前判断，去 PNG 元数据。空白表不覆盖现有人类回答；已发布哈希不可静默重写；封存工具拒绝草稿、未填表或变更 PDF。未执行人的封存/揭示步骤。
- 内部缺页 PDF 留 ignored results/work；当前 33 旧 C 包、2 新完整补页，75 包未发布。Poppler 实际栅格查看 P001 证据/像素/环境/模式表及 B001 证据/像素页；修复零贡献源图的大面积空白展示，未制造替代星。pypdf 文本检查匿名原型无 field/cohort/candidate ID/known-name/数值分数泄漏。Fontconfig 提示未阻止渲染，实际页面可读。
- 队列确认 C/CCD 与扩面同优先级。为执行用户审查优先，将本项目六个 bulk parent 的 Nice 从 0 临时改 1000，未取消运行分配、未改补跑、未使用另一个 photdis 项目的交互分配。原 Nice 写 ignored ledger；61558199 afterany C guard 在失败时恢复，成功时登记 afterany 61558007 恢复。恢复失败/完成仍须核对实际状态，不能假定已执行。
- 新 progress_20261119c：3142 完成、8 空场、13623.963586033948 owned deg²；5 retry 验收、10 live-covered、0 uncovered。初批新 CCD 仍仅 1 已测，9 任务仍排队，无新恢复率填表。
- NERSC 环境准备安装可选 reportlab 5.1.0/pypdf 7.1.1，pillow 13 已有；pyproject review extra 记录可选依赖。本地 PDF 用 bundled runtime。科学回归 41 项中 39 通过/2 可选 PDF 测试跳过，bundled runtime 实跑完整 5 项新测试通过；Python 编译和 shell 语法检查通过。
- 独立 CLI 烟测补查 package/脚本两种导入路径：validate 改为按 __package__ 选择相对/同目录导入，避免未安装 scripts namespace 的 bundled Python 无法执行 README 命令。validate/seal 的直接 --help 实跑通过，代码哈希已更新。
- 更新主线、PLAN、STATUS、DECISIONS、逐项验收和报告。新增组装链 61558755，依赖证据和最终环境任务；组装只置 materials_complete，实际全页栅格/匿名检查通过后才设 ready_for_human_review。保留已组装 PDF 哈希，禁止重生成改变用户所审版本。下一步：跟进 C/证据/环境链，按终态 manifest 补缺并核验调度恢复；75 包齐后组装、逐页检查并同步，再交给用户科学判读。同时继续既定 CCD 初批与后续物理 PS1 响应验证。

### 最新 GPT Pro 优先级、真实 shortlist 与新 CCD 配对

- 从 1fc30bd 清洁 main/远端同步状态继续。原生 read_thread 完整读取最新 af4ec677（6,831 字符，三轮、无后页）；首次 30,000 超接口上限，改 20,000 成功，原文留 ignored logs。未使用 computer use。认证失效后由用户自行完成 sshproxy，再验证 SSH 可用。
- 新增 shortlist_plan、v14_shortlist/index/context/archives 和定向测试：40 优先+35 分层盲审，按区内经验排名/C 稳定性跨区轮选，5′ 分离；真实最小间距 6.362′，输入/配置 hash 验证通过。旧首选表中已知系统距离别名移至环境审查后再冻结；初表保留。分层抽样有空间排除，尚不能估计统一审查完整度。
- 61556311 完成 P001 五模式新 C；61557017 复用 33 个同记录完整包（19 优先/14 审查，含 P001，不重复计数）。全部模式表同步，完整 PNG 留本地/NERSC，公开每个可用优先位置的最高 C 三联图。实际检查 P001/P007 CMD/像素、P002 像素，另检查 PS1 响应图。人工审查仅记录实际两项优先决策；35 个盲审未分级。
- P001 TS 95.58→去前三 63.16 仍是扩展星系碎片；61556641/61557190 完成发现/C 双中心上下文。P007 C 106.85→80.03，但在 Ursa Minor 约 44.7′ 环境，保持 L0/已知环境待辨。未改冻结阈值，未把新候选名称/物理类型写成发现。
- 新增独立 namespace 的 v14_repeat 三背景/144 潜在实现协议，首批 9 个 CCD 已提交。旧 native code 增加可选 shot seed（默认保持 483423），新 trial 唯一确定性 photon seed；PS1/native M_ini/int_IMF/phase 行逐项验证并保存共星族通带。防旧 namespace 覆盖测试通过。
- 61556313 真实 CCD smoke（2:54）与 61556503 部分测量（1:40）完成：100 kpc/10 pc、目标 V proxy −3、实际 −2.7519，5929 IMF/275 渲染曝光/83 输出匹配/54 PSF，可用成员 13→20；两深度均正确 μ20，C 去前三 23.63/29.81。仅 N=1，旧 56 与新实验分母分开，不声称整体收益。
- 新增实际 PS1 gr/i/形态阶段及 source-ID 留出审计。61556316/61556716 完成全场和 20′ 局部；g0=23–24 条件响应全场 14.8/31.7/29.1%，局部 12.2/29.3/23.6%。这不是恒星真值完备度；PS1 物理响应和三臂物理曲线待验收，不重复施加已含硬切选的最终概率。共享 realization ID 的背景 bootstrap 要保留跨背景依赖。
- P002/P007 CADC 和 NOIRLab 元数据实际查询已保存。NOIRLab 仅找到 North LS 家族 90Prime/Mosaic3，CADC SSL/超时；独立深双波段覆盖仍未知，没有下载无证据的新像素或把服务错误写成无覆盖。
- progress_20261119b 实际审计：3117 完成、8 无 gr、13456.908092206788 owned deg²；4 补跑已验收、11 live-covered、0 uncovered。新作业和实际 Slurm 快照单独保存；61556312 四分片与 61556314 九试验等待 Priority，61556315/61556642 等待 Dependency。
- 更新 README、PLAN、主线/决策/状态、A–E 验收与第十四轮报告。运行 unittest discover：36 passed；改动 Python 编译、5 个 shell 的 bash -n 通过。实际包 hash/75 个独立位置与 33 个复用 C 表验收通过；发布前执行 git diff --check 和暂存白名单检查。
- 下一步：按现有 manifest 继续候选 C 与首批 CCD，失败再扣除 live 覆盖补跑；完成实际盲审/弱控及独立影像筛查，验证 PS1 源响应后再完成注册重复与物理区间。μ≤20.75/0.5′ 保持冻结；无支持的 50% 等值线、种群推断和“新增面积”主张不作。

### 恢复完整评审、验收快照与生产样本分离

- 从 452d7f3 恢复；status/branch/fetch/15 条历史、WORKLOG、PLAN 和项目规则已核对，main 与远端一致。
- 内置 read_thread 恢复。以 turnLimit=10、每消息最多 20,000 字符完整读取“恢复项目进度”两轮、无后续游标；最新评审 9,387 字符，完整副本留 ignored logs。首次请求 60,000 超限，被拒后按接口上限重试成功。未使用 computer use。
- 按完整评审将路线 B 设为稳定论文主线，发现路线继续；新增 PRO_REVIEW_CHECKLIST 对应 A–E、距离/角尺度、光度随机实现、区域/场际不确定度、种群推断前提及五组论文图。未完成项明确待验收。
- 61511922 已完成（43:41）。同步区域聚合、候选索引和两坐标图册。索引 11,217 记录、31,846 模式、7,000 临时关联；图册 2,992 个新栅格、13 个极区场已包括，逐场 hash 与后续审计相符，ICRS PNG 已目视检查。新审计 3,078 完成、6 空场、13,323.227843364195 owned deg²；比前次增加 152 场、639.4782484567901 deg²。图册、候选汇总与最新面积仍各有时钟。
- 七 CCD 背景的 7 个空白、56 个物理实现持续完整。原补跑 3 场完成。sacct 暂漏掉仍 PENDING 的 61510268_3，导致旧审计误报一个缺口；改为展开 squeue 与记账交叉，新增防重复回归测试，并支持新补跑 CSV/hash 登记。
- 真正新缺口为 South DELVE extension 0142/0143（原 61469850_17 TIMEOUT）。第一次请求采用内部有效 QOS regular_1 被拒，无作业产生；改用已有脚本中经过实际提交的用户入口 regular，成功提交 61554330（2 单场、每场 56 GB/2h），登记不可变清单并追加 61470263 依赖。新审计原 3 场验收、12 场有活跃补跑覆盖、零新增未覆盖失败。尚未计作完成。
- 新增 v14_production.py 与针对开发/替代档泄漏的测试。实际运行仅计 R14 已完成评价场、A 基线 main/0.3：5,614 记录、5,568 临时关联、1,026 个同资格成功 C。按候选汇总时钟计算分区面积与审查成本。历史记录留总索引；缺失人工审查、后随及未标定分区计数留空。全距离原始峰与主分支候选分开标注，不冒充端到端概率。
- 更新 finalize 的 catalogue/snapshot 阶段自动生成增量生产表；更新主线、决策、状态、报告与图册说明。新 Python 编译、6 项定向测试及真实聚合表重放通过；完整回归与 shell 检查见本次验收。原始像素和逐源表仍留 NERSC。
- 下一步：完成队列和历史生产资格/面积对账；依清单冻结 3–5 背景重复与跨背景标准，再收敛 30–50 个统一候选。μ≤20.75 生产边界保持不变，0706 保持 L0。

## 2026-11-18

### 13:55 UTC+8 逐场复核

- 以 a8801b8 开始；fetch 后 main 与远端一致。重新运行 v14_manifest_audit.py 与 v14_continue_audit.py，结果保存 progress_20261118c，保留 a/b 快照。
- 6,891 个登记场中 2,926 完成、5 个无有效 gr，owned 面积仍为 12,683.749594907405 deg²；13 个原缺失场均由 61510268 活跃队列覆盖，零新增未覆盖失败。61511922 仍 PENDING，61510994 TIMEOUT。没有新补跑提交。
- 七背景的 7 个空白、56 个 CCD 注入及测量继续完整。逐场、逐层、CCD、补跑与未覆盖清单五张表与 b 快照逐字节一致；只更新审计和队列时钟。九项聚合/元数据文件按白名单同步本地。
- 目标新对话为“恢复项目进度”6afc5b3b-3174-83e9-a31b-c698b4767c0e。其预览的最新回复仅引用占位符，未取得 GPT Pro 正文。确认应用日志中另一聊天存在 read_thread 成功记录，但本聊天当前工具清单未暴露该接口；连接入口搜索未找到替代读取能力。未使用 computer use，未把推测当作最新要求修改科学范围。
- 更新 STATUS、PLAN、第十四轮报告；下步保留现有队列、按终态 manifest 验收，并在完整新建议可读取后逐条落实。

### BASS 扩大标定已完成与对话访问边界

- sacct 再查：61514532 COMPLETED（01:11），61511922 和 61510268 仍 PENDING；61510994 保持 TIMEOUT。没有重复提交已有覆盖的补跑。
- 按明确文件白名单同步 BASS summary、逐产品聚合表及 PNG/PDF/SVG；原始像素与逐源表仍留 NERSC。18 个参考星/波段、各 6 个留出，g₀/r₀ 的 1.5″ 孔径 5σ 深度为 23.6717/23.2785。核心完整、单砖背景环 49.1%。原生冻结模板最亮 stage-1 主序点 g₀=22.9351；不能据孔径深度认定星族确认或完备度。
- 更新 PLAN、STATUS、PROJECT_MEMORY 和第十四轮报告；保留 initial_summary 及之前的验收快照，新验收独立记录当前产物 hash。核对 JSON/CSV 数字、图像标注及五项远端 hash，未改搜索或切点。
- 用户要求停止 computer use，已停止。当前工具列表没有 read_thread，所给 ChatGPT 预览截断，不能声称读完最新 GPT Pro 全文。新建议依赖的范围改动等待完整消息，已授权的续跑与同步继续。
- 下一步：跟进现有正式补跑/汇总并按 manifest 验收；0706 保持 L0。取得完整新建议后逐条与当前实测产物核对。

### 第十四轮再次跟进（12:18 起）

- 起点 07d2467 与 origin/main 一致，工作树干净；按 Git、WORKLOG、PLAN、项目规则恢复上下文。
- 61510994 为 TIMEOUT（29:07）；61511922 仍在正式队列等待。新增逐场与 Slurm 数组交叉审计，十三个原缺失场均由 61510268 覆盖，零个新未覆盖终止缺口。完整场和有效面积现为 2,926 / 12,683.750 deg²，比前次多 4 场、37.238 deg²。新审计放在 progress_20261118b，保留原快照。
- 61513679 在 CPU 节点完成已完成分区的候选索引和图册（17:38）；61511922 等待其结束以避免写入竞争。候选目录已有 11,134 记录、30,466 模式、6,938 个临时关联，仍含开发/多档位记录，人工审查未完成。
- CADC 本地与 NERSC 两个出口各试 ROI GET、ROI POST、最小健康查询，共六次均 503/TLS EOF。记录完整请求、方法、错误和端点；CFHT 覆盖保持未知，没有新深 g 像素可下载。0706 继续 L0。
- 61514438 在 58 秒内完成既有独立 BASS 原生图像的覆盖、掩膜和孔径深度测量。初测 g₀/r₀≈23.58/23.18，核心完整、背景环 49.1%；使用冻结官方颜色项及本地 Tractor 透过率。4/5 个标定星偏少，将离核参考半径扩大至 5′，61514532 排队。原始图像与逐源值仍留 NERSC。
- 为小型标定试验尝试 shared_interactive 分配 61514571，返回节点 down/drained/reserved 且未获得资源；取消该分配，释放暂时挂起的 61514532，恢复正式批队列等待。全区任务未改阈值或几何。
- 图册输入 hash 核验与目视验收后追查 arcsin 警告：13 个极区场的包围盒纬度为 NaN，导致完成掩膜漏绘 37.8929783951 deg²；原生面积仍在。修复 field_bounds 的物理纬度裁剪，保留 Field.sky 对无效像素的 NaN。修正版待 61511922 重绘，现有图像保留已标注限制。
- 尝试为 dense/extension 数组增加时限时，NERSC 因用户剩余额度拒绝 outside-census 整组扩时请求。恢复整批任务的原有 80 分钟上限，不扩大整组预算；仅十三个具体补跑保留已接受的 2 小时限额。
- 25 项单元测试通过，其中新测试验证完成结果优先、活跃补跑不重复提交、未知 Slurm 状态不推断补跑资格。图像支持测试确认保留 CLUSTER/RESOLVED 位、排除 WISE_GAIA 与零逆方差；编译检查通过。

### 第十四轮实测核查与 0706 独立成像

- 恢复 `abd47db`、WORKLOG、PLAN 和分区/注入 manifest。对 6,891 个登记单元逐场检查定义 hash、终态、去重表和 owned coverage，七个图像背景的 56 次 Tractor 注入及测量全部完整。审计表在 `results/v14/progress_20261118`。
- 核验 2,922 个实际完成场，新增有效面积 12,646.511 deg²。North 主区和 South PS1 残余场已处理完，South DELVE、DES 及扩展数组继续。依据终止失败任务与 manifest 的交集，只登记 13 个缺失场补跑为 61510268。提升内存并减少同节点并发，避免重复已完成场。
- 61510285 在 HOME 上的 flock 返回 524。锁移至 scratch，并实际验证加锁成功，随后以 61510733 重提汇总。考虑已测约 16 GB 的汇总内存和文件系统延迟，待运行汇总改为 100 GB / 4 小时；61510733 最终为 TIMEOUT，运行 30:26，分区产物已保留；61511922 现等待正式队列调度兜底。debug 数组重试因 QOSMaxSubmitJobPerUserLimit 被 Slurm 拒绝，原正式重试数组保留。
- PS1、SDSS、NOIRLab、HSC、SMOKA、Gemini 与空间望远镜档案围绕冻结 0706 实查。CADC 返回 503/TLS 错误，CFHT 覆盖仍未知。DTN 连接提前关闭，改由登录节点传输，像素分析继续在 Slurm。
- 下载 PS1 gr、8 帧 SDSS gr 和 3 次独立 DECam i 的有限 CCD 产品到 scratch。61510489 完成独立 BASS 和 PS1 多模式，61510609 完成 PS1 冻结检验。BASS C TS=4.964、去前三源 TS=0，PS1 固定 C TS=0，保留 L0。
- 61510836 完成像素深度和实际 CMD，完整核心的 PS1 / SDSS g₀ 深度约 22.13 / 22.45，独立 DECam i₀ 约 22.30，不能确认暗端星族。排除无效 PS1 坐标并统一 sky-offset frame；目视发现二维 WCS 网格拼接造成图像拉伸，改用 stack(axis=-1)，由 61510733.0 重导出并加入独立 i 对应源统计，重复的待运行作业 61511117 取消。原始像素和逐源测光留在 scratch。
- 61510994 以 112 GB、双 worker、29 分钟优先补跑这 13 场，正式数组 61510268 设为 afterany 兜底。相关分区汇总已追加重试依赖，避免先汇总漏掉补跑结果。两个运行中的 Python 进程出现 DVS/IPC 的 D 状态，8 分钟的 CPU 分别约 49/18 秒，记录为共享文件系统 I/O 延迟，未认定官方故障。
- South DELVE 当前完成场的冻结主档为 2,240 组 / 3,005.425 deg²，0.745 组/deg²；South PS1 残余碎片 1.223 组/deg²。记录审查成本迁移，未按新候选数重调阈值。
- 本地提交 c948908 已推送。远程 verification-v7 是运行快照目录，git fetch 返回非 Git 工作树；没有修改其 Git 元数据，继续用同步文件及执行代码 hash 追溯。
- 按完成 provenance 白名单同步 24 个第十四轮 C 分片，含 624 组、1,685 个成功模式；这些结果仍待图像审查，不能据此晋级。
- 本地 20 项回归测试、编译和 shell 语法检查通过；合成二维 WCS 回环和带孔洞像素支持烟测通过。七背景配对汇总核验逐实现的物理参数、模型、种子和位置相同，输出 trial-level 保守区间，未替代场际不确定度。NERSC 原生 bash 入口使用 mock srun 验证双 worker 的成功路径和失败退出码传递。


## 2026-11-17

### 第十四轮全 DR11 首批结果

- 对照全足迹任务书和 `fa8ff0e`。新增 `coverage_history.py` 和 `scripts/v14_*`，用含真实图像掩膜的旧搜索结果进行像素去重，独立登记高纬主样本、扩展层和 census 外天区。
- 61469680 的 YAML 写入失败源于 NumPy float64 标量，已把面积标量标准化。61469764 完成 1,484 份历史栅格的重算并成功冻结 6,884 个残余单元。
- 61469829 已开始 South PS1。其他分区、历史候选复核、7 个图像背景和后续汇总均在正式 NERSC 批处理执行或等待依赖，详见 `docs/STATUS.md`。
- 61469723 的 Boötes V 对照在原生南北共同天空恢复同一距离模式，两个峰相隔约 0.34′。61470535 完成首个物理图像场的六次盲扫，基线和加深均为 3/6。61469874 用作者冻结 PS1 DR1 模型比较 240 个已执行的注入位置。
- 统一候选目录完成第一版。保留原始过线模式、候选复核和跨版本关联。已运行 20 项测试、Python 编译和批处理语法检查。
- 继续同步实际搜索栅格和测量结果，按新图像背景与固定审核预算重估分区选择响应。此次快照供续跑和先行科学比较。


- 首批真实盲扫触发残余所有权 `unit` 未导入，修复后增加实际砖元信息所有权测试并重试 61470438/39。61470501 快照已验收 71 场、0.9316 有效 deg² 和零新增过线组。
- 8 砖真实数据逐像素验证共享位掩膜缓存。缓存与原 FITS 路径全部一致。61469805/06 补审 231 组及 274 模式，统一目录使用南北真实 SGA 交叉表。61470672 生成三个紧致 L0 诊断和图像。初次快照未找到其他历史 revision 的弱源聚合表，按文件白名单补齐后 61470501 重放。

### 第十三轮 South PS1 补扫与源检测校准

- 完整读完 GPT Pro 对 `b70e5ae` 的评估并设 goal。冻结南区 A 主档和共同天空试验的三条臂。分层登记七南三北背景，按双波段深度、g seeing 和点源密度配出三对。
- 61464521 登记 339 个互斥核。61465403 登记 738 个碎片所有权单元，代理面积分别为 411.795 和 945.254 deg²。61464563、61465477 执行盲扫。碎片注册的 YAML 数值类型已转为 Python 标量，原失败作业 61465151、61465295 已替换。
- 61465088–61465090 完成三块真实曝光的 LegacyPipe 空白复跑。修复正式 Gaia DR3 分块前缀和 CCD 标头字段后，61465310 完成 18 个 CCD 图像注入。检测与形态分类通过原生联合光学流程，三场统计和盲搜由 61465459–61465461 执行。
- 本地单元测试与注册哈希、几何、RA 缝核查通过。PS1 原始页，注入源和 Tractor 产品留在 Perlmutter scratch。
- 两批全部完成 1,077 个核心、1,636.598 有效 deg²。合并主档 370 组和严格档 127 组。61465404/61465478 的 228 个 C 模式均拟合完成。SGA FITS 使用真实小写字段和 REF_CAT/REF_ID，修复初次别名误用。
- 240 次配对完成。南区 59/68/48，北区 23/27/22。三对南北背景整数成员数及完整 IMF 实现逐试验相同。原生注入流程下固定盲扫基线 8/18、加深 5/18。选择函数优先扩充 South PS1 约 100 kpc 的真实响应测量。
- 核对 Palomar 14 的文献坐标、距模与延展结构。先前重点组和相邻核心响应均在约 5′ 内。Hercules 再恢复，M33 周边高分峰标为已知背景，未晋级 L1。生产切点保持冻结。
- 61468590 修正图册中最近栅格采样跨 census 边界的显示计数，并核查残余几何和实际有效掩膜。盲扫分数和每场实际曝光面积沿用原成果。

### 第十二轮紧致系统主线

- 阅读完整 GPT Pro 五阶段任务书并设 goal。核对 Tan Table 8、公开 PS1 DR1 选择函数、Gaussian 诊断图样式和近期 Euclid 公布坐标。冻结四层 A 的旧生产策略。
- 61461645 注册第一批 47 场。61461759 额外注册 31 个 2° South PS1 缺口。61461693、61461695、61461697、61461698、61461830 运行新扫描。出现单场内存不足后以 61462399 单独提高步内存，复用其它 DES 场结果。
- 61461656/61461657 完成六个 Tan 对照的两种深度盲扫。61461783 实测正式匹配、正确距模、掩膜和目录处理。61461687/61461689 用历史原始峰复现并重新标定 μ=21.0。61461738/61461739 完成六个真实砖块的共加图像注入。
- 新共同有效天空的 PS1 DR2 取数改到 DTN 并用已验证的 Perlmutter scratch 路径。文件锁与校验 manifest 使下载可并行并安全重启。发布的 PS1 DR1 模型单独计算。
- 四层和补隙 78 场盲扫全部完成，691.838 有效 deg²。新 South PS1 首要 L0 的独立 PS1 固定中心似然较弱。61462491 完成 PS1 与 Gaia 过滤对照，61462589 核对 NOIRLab 拟独立 DECam g 访次。
- 初次配对试验发现模拟天球坐标赋值顺序错误，已修正并重提受影响的 North 与 South 作业。18 项本地回归测试、脚本编译和 shell 语法通过。
- 完成 170 个物理配对与 8 个星族敏感性对照。新 South 68 对中基线/加深/PS1 为 22/30/22，North 68 对为 29/28/32。作者 DR1 模型 61464044 在 170 个相同位置计算完毕，依赖沿用已验证归档版本。
- 同天空六对照 18 个目标场全部完成，五个目标可比较。固定审查量通过 LS 基线/加深/PS1 为 3/4/1。主盲搜、C、PS1 和 Gaia 档案试验分开验收。M 106 等真背景产生多个很高的 A/C 模式。
- 检查绝对有效孔径分母并重跑 61464109/11/12，宽尺度 Boötes III 保留与扫描上限并列的质量列。校验 78 个冻结 manifest、268 个唯一组、配对成员数、三种图格式和公开发布白名单。科学报告给出新增、限制及下一步。

### 第十一轮南北分区与 DES 风格诊断

- 完整读取 GPT Pro 对 `07a04f7` 的评审，候选保留公开档案证据，后随移出当前计划。实现原生 North/South 输入和 BASS gr 模板。四个 North 普通盲恢复均过各自发布档；420 个 PS1 亮星对应源验证颜色项。
- 61459498 固定 56 个互斥核心。61459554–61459560 全部扫描完成；North 253.026、South PS1 185.468、South DELVE 68.083、South DES 67.467 有效 deg²。61459725/27/28 初次汇总遇到 YAML 数字键在 JSON 清单中字符串化，归一化后重跑完成，无需重扫。
- 61459712 核对 census 重叠，South 代理面积 67.7% 属于 DES+DELVE。61459805 验证最近砖深度外推；未来用砖边界检查。61459831 在 1.5° 接缝方场测得组合后零面积重叠。
- 61459604 生成 12 套三种格式的大图、紧致放大和控制图。North 留出主档 0.420 组/deg²，严格档 0.119；保留两个冻结档。61459943 完成分区优先图并识别已知 Tucana V。核对产物发现小数档位的文件名被误作后缀，修复后用 61460256 重导出八套。继续 South PS1，额外检验 North 接缝和 DELVE 审查率。
- 本地 18 项单元测试、Python 编译、shell 语法、区域交集和图格式校验通过。

### 第十轮 survey_63 深成像与配对试验

- 完整读取 GPT Pro 对 `aac2ad6` 的评审。优先调查 survey_63 核心独立深 g。用 `scripts/audit_survey63_archives.py` 保存 Gemini、MAST、HSC-SSP、SMOKA 和扩大 NOIRLab 结果；查验正控制。当前公开产品无合格像素，WHIGS 实际访次待查。
- NERSC DTN 下载四帧 CFHT r 的宽切图。61458390 跑 `cfht_depth`，核心与控制环两次完整孔径覆盖 100%/96.9%，r₀ 深度 24.16/24.34。按官方 ETC 查询编制独立 g/r 观测方案。
- 61458469/70 因运行器指向 v6 的配置目录退出。显式固定 v3 背景配置并比对 v4 搜索策略。61458572/61458618 完成 16 个远距配对，位置检出为 7/12/11。修复 PS1 响应的零生成成员边界，加回归测试。
- 61458992 下载并核验官方 UNIONS 规划 HEALPix，接触核心的 4 个像素均为 0。61458979 完成五组 PS1 复核，全部 L0。因共享队列等待，将 61458659 和 61458731 改为 CPU 交互分配。
- 本地 14 项回归单测、Python 编译、Slurm 脚本语法通过，第九轮汇总逐字节重放。第十轮聚合结果与图按白名单同步。
- 下一步争取独立深双色，实测图像检测、混叠和形态响应，再用条件相同的未参与阈值标定背景检验增益。

### 第九轮独立档案、盲审与选择响应

- 完整读取 GPT Pro 对 `6e9d20b` 的评审。冻结 24 组分层样本和弱对照。盲判先提交 `69da653`，再揭示。19 组低优先、5 组疑难。DELVE 3/5 通过，DELVE 4 为疑难，DELVE 7 归上游。保留复核列表。
- SMOKA、CADC、HSCLA、Euclid、NOIRLab 档案实查。HSCLA 401，Computer Use 两次初始化超时。NERSC DTN 下载独立 DECam g CCD、权重和 DQ。61453320 与 61454040 核验与 DR11 重复的曝光；61453646、61454273 测量 WCS，61454570 测量有效孔径覆盖和空孔径深度。仅 51.7% 核心可用，5σ g₀ 约 23，保留 survey_63 L0。
- 61452821 使用 Euclid DR1 官方 MOC 重新计算剩余 PS1 代理面积，重叠 4.511 deg²。Gatto 等三处新系统已进入公开新颖性核查；其发布中心在 Wide MOC 中全部通过正控制。
- 61453177 在真实背景的冻结注入位置计算作者发布的 PS1 DR1 模型概率。61452683 完成全距离网格试跑，61454095 按匹配标定的主距离分支复算。正式比较使用后者的等审查成本结果。32 对位置检出为 20/24/19（LS 基线/加深/PS1 DR2）。
- 重放 `scripts/blind_triage.py` 映射哈希、核对 Euclid 正控制和面积守恒，运行 Python 编译与 13 项单元测试。下一步以深 g 确认和少量实测图像注入校准为主。

### 第八轮候选复核与扩面验收

- 完整读取 GPT Pro 最新评审。冻结 `survey14.yaml` 的双距离检验及 `survey63`、`survey51` 的独立目录条件。保持生产 A 搜索、掩膜与阈值冻结。
- 61449606 完成 survey_14 Gaia 与共享掩膜测光。61449743 的 DESI 交叉匹配识别 QSO。61449857 第二步提前中止，61450106 完成双目录统一剔除检验。
- 61449743 完成 expand_03 HSC/CFHT 颜色、孔径和空间项测试。两个固定距离的 C TS 为零。CADC TAP 返回标定 r 曝光，限定仪器中心锥未见匹配的标定 g。
- 61449945 完成 survey_63 和 survey_51 的 PS1、Gaia 与 DESI。61450917 完成 survey_63 亮切选与 PS1 局部 C 多模式。61450711 下载四个 CFHT r 小切图，全部覆盖冻结中心。SIMBAD、VizieR、UCC 及文献中心结果见 `docs/novelty_audit.md`。
- 61446693_1 的 A 产物完整、初次 C 超时；61449552_1 重新完成该批 C。61450142 的预览验证了覆盖栅格扣除。61451195 完成严格汇总、逐场 A manifest 与 C 模式核对。195 场 935.213 有效 deg²，619 个 C 模式，24 个重点图像审查。
- 验证用 `.venv/bin/python -m compileall -q src scripts/novelty_audit.py`、`.venv/bin/python -m unittest discover -s tests` 与 `bash -n scripts/v6.sh scripts/v7_rollout.sh`。同步限于版本配置、聚合论文/搜索结果与诊断图。
- 后续优先核实 survey_63 独立双色星族与距离，并按已审查负担决定下一次登记范围。

### 第七轮档案取数与扩面执行

- 完整读取 GPT Pro 最新评审。通过 NERSC DTN 取得三个 SMOKA 包，原始 FITS 和校验文件位于 scratch。三帧 CHECKSUM/DATASUM 通过。
- 61445922 完成 LS 与 PS1 统一 Gaia 切选。LS 100 kpc C TS 21.765，进一步去掉两个自行不相容亮源后为 17.432。
- 61446174 校验 HSC 两帧暂定 g₀,5σ=24.29。61446586 完成 CFHT r 背景环覆盖。早期双色程序因 PS1 坐标占位值退出，随后修复并验证。更换重采样网格时发现需按像素面积保留通量，补回归测试，61446817 重算像素面积后发现共同环带仍有光度尺度偏差。61447140 用中心外匹配和留出验证完成叠加零点，最终 g₀,5σ≈23.64。独立计数有弱反差，C 共同星族证据弱。
- 执行 SIMBAD、VizieR、UCC 和文献中心比较。审计文档及带日期的结果表在仓库。
- 61445835 登记 9 个高覆盖率场，61445946 实扫，61446805 合并和复核。61446055 完成覆盖代理估计。61446606、61446637 相继登记 74 个 3° 场和 112 个 2° 场，随冻结配置保存结果。
- 61446693 和 61446745 分批运行扩面，61446828 为依赖汇总。已验证历史字段去重、冻结配置和队列状态。

### 第六轮独立候选验证

- 完整读取 GPT Pro 对 `8f96b23` 的评审。先冻结候选位置、星族尺度、PS1 切选及对照，随后获取独立目录。PS1 61414189 和统一 Gaia 前景剔除 61415314 完成。61416790 补齐局部 A→C 多模式与亮源自行差。
- 61415584 核验四个有效 CFHT r 切图。Subaru SMOKA 精确到 CCD 的公开头信息支持三个候选核心 g 曝光，标定科学像素待取得。DESI DR2 目标匹配为零。亮源污染和距离多解并存，保留优先 L0。
- 61414956 完成 96 组掩膜随机对照。2′ 内实测 61 组，匹配随机期望 54.15，逐块区间跨零。维持生产掩膜。
- 61415699.0 完成 DELVE 7，另两背景首次运行发现过小切块筛选前需要裁剪母目录。修复后 61415987 完成八对，空间过线 3/8 与 5/8。DELVE 7 加深臂只有位置相容，最佳距离模数较文献值低 1.62 mag。
- 严格历史重叠代理下的前两次选区未达到目标数量。61415505 使用调整后的 3° 选区注册 20 块。61415574 完成第一批。两批复核重试采用 `srun bash` 和与分配一致的 CPU 请求。61416781 完成第二批扩面和两批复核。20 个完整 manifest 与冻结配置逐一通过核对，168.204 有效 deg²、39/6 组、48 个 C 模式。核查全部 39 组图像，无 L1。

### 第五轮实测跟进

- 三批盲扫、C 和总表完成。PS1 339.769 有效 deg² 留下 96/35 组，DES 20.526 有效 deg² 留下 3/0 组。完成 99 个组的图像检查和 193 个过线模式。第三批 61409947，第三批 C 和汇总 61411315。沿用两个冻结阈值。
- 优先验证组 `expand_03-A_base-0.3-003`。61409662 的亮限与 S/N 检查均保留信号。PS1 有 9/9 个高权重源对应体，其中 7 个符合其点源切选。M33 邻域的宽响应保留审查计数；结果继续作为 L0 报告。
- 完成四场 24 对结果。双方入样代理下 LS 基线、LS 加深、PS1 空间检出为 12/24、20/24、12/24。0.25′ 同成本在两个真实对照及 8 对新注入中没有新增空间恢复。记录实际调度和每组诊断。

- 共享批处理候补期间改用共享交互 CPU 分配。61407330 首次直接执行脚本遇到可执行位限制，改用 `srun bash`。61407356 复核 10 个弱源组的 30 个模式。预揭示分级 commit `d7d0250` 冻结后，61408397 完成公开成员匹配，三系统均进入跟进档。
- 61407380 完成首批剩余九块。61408545 的第 0 步以冻结切点汇总首批。12 个 PS1 分区合计 104.538 有效 deg²、35/17 组，两个 DES 对照合计 20.526 有效 deg²、3/0 组。该分配随后启动第二批扫描。首批 C 复核并行在 61408674 执行。
- LS–PS1 的 `fresh_05` 作业 61405133 完成并同步六个真实背景配对的聚合产物。两层选择分别得到 2/6、6/6、3/6 和 0/6、4/6、2/6 的空间检出。其他背景继续处理。

## 2026-11-16

### 第五轮受控扩面

- 61404654–61404656 三个弱源扫描完成。首批扩面前五块实际有效面积 37.429 deg²，其中 expand_02 为 3.618 deg²。保留完整场与生产掩膜。
- 前两个对称响应作业 61405130/31 写试验记录时重复提供 PS1 的未校准计数。修复记录字段，并用 LS 自身加深上限校准条件形态响应。已有 11 项测试通过，以 61406369/70 重提两块。另两块启动前已同步修订。

- 完整读取 GPT Pro 对 `0b31cc5` 的最新评审。复用 A 基线测光、模板、掩膜、分组及两个切点；冻结 38 个新块。36 个 PS1 分区搜索块的代理面积 371.987 deg²，2 个 DES 深搜对照合计代理面积 20.55 deg²。科学报告以逐场掩膜实测为准。
- 选区作业 61404680。保留实际选择快照和哈希。用 Rubin DP1 正式中心表复核粗略重叠，只有深搜对照 expand_37 的 DP1 标记改变，生产几何和 36 块的优先标记保持登记时状态。HSC、KiDS、Rubin 预览仅审计名义成像重叠，UNIONS、后续 Rubin 及实际卫星搜索掩膜仍缺精确覆盖。
- 三批固定发现依次为 61404810/11/12、61404813/14/15、61404817/18/19。上一批候选整理完成后下一批扫描；组内 C 与下一批扫描可并行。汇总 61405179。实测图像与审查明确保留原始候选组计数。
- 三个弱源重新按相同完整网格和切点盲扫 61404654–61404656，候选整理与盲复核为 61404657、61404658。先冻结测光图像判断，然后用 Cerny 等公开成员表核验。主流程不会收到文献中心、距离、成员或 Gaia 先验。
- 四个实测匹配场各 6 次共享潜在系统，条件光度与双向代理响应共用标准化噪声、合格者随机数。已提交 61405130、61405131、61405133、61405134。弱端误差另按源类型统计。0.25′ 匹配先导在同一高分辨率网格对照 4 个开发块及 DELVE 4/5，单独标定审查成本。
- 通过 Python 语法、Slurm 脚本和已有 11 项测试。原始逐源与成员表留在 scratch。

### 第四轮冻结与执行

- 完整读取 GPT Pro 对 `48238a4` 的评审。使用六个既定独立场，A 基线主切点 6.137901371660258，辅助切点 6.9232059661508565。冻结配置、掩膜、网格、分组和提交后备规则；评价区候选组数由固定切点决定。
- 按冻结规则提交 61400474–61400479 与汇总 61400480。新增两处预登记检出控制 61400644、61400645，保持真实盲扫输入与注入输入彼此独立。
- C 复核改为查询组内每条过线距离—尺度假设，逐模式记录拟合及前三贡献源敏感性，按目标与源位置分别提取共加图。开发场复核 61400540，独立场复核 61400541。
- 实现原四个跨巡天案例的逐层重放与显式 PS1 i 波段响应。以同区 LS 高信噪点源作形态测量代理，并输出筛选前后误差曲线。作业 61400619、61400620。
- 优先对 DELVE 4/5 做联合孔径覆盖预检 61400542。新匹配阈值开发补场 fresh_05 和 fresh_09 已开始分页获取。LS 搜索阈值与 0.5′–4′ 跨巡天阈值各自固定。
- `python -m py_compile`、十项单元测试和 Slurm shell 语法通过。等待真实作业产物后才能更新数值结论。
- 完成开发场 18 组、23 模式重审。一个组的最高 TS 改为 0.069，所有模式去除前三贡献源后最高 TS 0.499。两处紧致对照均有完整共同中心，获取与搜索作业 61401586、61401587 已提交，扩大匹配校准 61401588 等待扫描结果。
- 四例 v3 重放全部匹配原可用成员与空间恢复。测量与 PS1 i/形态修正后空间恢复为 1/4、2/4、0/4。该四例确定了结果对入样响应的敏感性。
- 独立盲扫六场全部完成，冻结主档 23 组、辅助档 5 组。最高分盲恢复 Hercules，提交 61402454 审计目录标记。两处独立条件控制均完工，38 颗可用成员的一处通过主切点。
- 新匹配场 fresh_05 初作业 61400737 在记录 PS1 逐阶段样本数时引用了抽取函数的局部变量。修复为已去重的测量行数，加回归测试。以 61402598 重跑，并更新扩大匹配汇总 61401588 的依赖。十一项测试通过。

- 完成独立复核的 23 组、49 模式，逐组检查图像。22:10 作业 61400541 和 61401588 都已完成。保留 23 个原始组计数，标记 3 个 Hercules 相关响应与 20 个 L0。
- 匹配阈值开发面积 16.851 deg²。等成本下 LS 基线和加深都恢复了两个新紧致对照。重放、科学报告、逐模板复查、222 张图与 `sacct` 审计完成核验。

### 第三轮恢复跟进

- 19:05 实查常规与共享 CPU 分区为 down；19:08 共享作业开始调度。已看到六个开发场、三个宽系统诊断及三块 LS–PS1 场为 RUNNING。
- 重查 Pegasus IV 第 13 个锥的发回数据，第一页尾与第二页首恰有一个相同 objID，其余顺序正常。放行向前推进的等边界，继续拒绝倒序和停滞，保留重复计数。八项本地测试通过。用已校验的相邻页断点续传，Pegasus IV 搜索在其输入就绪时自动释放。
- 六个开发场的 12 份扫描 manifest 与三个隔离注入诊断同步完成。61.100 有效 deg²。80 pc 的 26–28 颗可用成员组在隔离后仍低于旧场切点；一处 45 颗未过线、65 颗过线。
- 同步并核验四块 LS–PS1 场和四套共享潜在成员注入。Pegasus IV 三样本均恢复，Aquarius IV 缺少共同有效中心。四组注入的空间检出结果为 2/4、2/4、3/4。
- 同步 18 个 A 基线组的复核表和 66 张有效 PNG，人工核查 g/r 面板。无候选晋级 L1。核验 `sacct` 第三轮 18 项作业全部 COMPLETED、0:0。更新第三轮科学报告、项目主线与下一步计划。

### 第三轮评审与执行

- 完整读取 GPT Pro 对 `9c3ab33` 的评审。将 `docs/PROJECT_MEMORY.md` 更新为当前科学主线入口。
- 新增 `group_budget`，用 v2 真实峰表的有界前缀重算天空组预算。截断检查通过。A 两种深度均检出 6/7 个位置，旧回归场入组 0 和 5。最高排名的正确距离分别为 2/7 和 4/7。
- 新增 `matched`、`ps1_tiles`、`matched_inject`、`wide_diagnostic` 与 v3 Slurm 入口。已验证 25 锥几何、真实 PS1 分页返回和两套 PARSEC 物理行散列一致。
- 运行 `python -m unittest discover -s tests` 六项通过，`py_compile` 和 bash 语法检查通过。0.90° API 查询超时后收敛到 0.49° 分页；共享任务使用 `sbatch -A desi -q shared` 路由到实际 CPU 分区。已提交脚本读取快照 configs 根层，隔离版已镜像 v3 配置以兼容队列中的脚本；新版脚本直接引用 configs/v3。
- 已同步隔离版到 NERSC 和提交任务。开发和宽系统作业等待 `PartitionDown` 解除，PS1 正在分场下载。实际运行状态见 `docs/STATUS.md`。完成新开发场比较和候选审查后冻结政策，再打开评价场。

### 第一、二轮

- Initialized a dedicated project with a clean Git history. Confirmed GitHub identity and active Perlmutter authentication.
- Matched the standalone prompt and benchmark JSON to their ZIP counterparts by SHA-256. The ZIP reports public product checks.
- Wrote the bounded DR11 loader, independent coadd area raster, fixed 37-by-6 A/B scan and candidate C refit. Local numerical smoke check passed projection across RA=0, ranked peaks, dedup lineage and finite C membership.
- First Slurm probe 61392397 exposed missing NOBS_G/R in the brick summary. Replaced that prefilter with positive brick PSFDEPTH and kept image-level nexp checks in both bands.
- Submitted A/B control jobs 61392446–61392448 and a census selection job 61392449 on CPU/QOS shared. Submitted corrected schema probe 61392470 on debug.
- 修正探测 61392470 完成。Boötes I 核区可用 gr 99.626%，951 个 PSF。保留切选表和图。
- 基线盲扫 A/B 恢复 Boötes I 和 Coma Berenices，A 恢复 Pegasus IV。中心诊断及方法误差分别记录。
- 使用 61392448 空闲核运行独立面积筛选，冻结 28.533 deg² 的 PS1 盲场及 3.850 deg² DES 对照。提交基础/加深对照和 96 个条件注入试验。下一步用已冻结评价区域评估审查成本，再查看候选。
- 盲场作业 61392821–61392829 完成，冻结 28.533 deg²，外加 3.850 deg² DES 对照。0.3 档基线 A/B 留出峰 3/10，主分支恢复 3/4 和 2/4。
- Virgo II 初作业到时，通过缓存重跑 61393098 和预定加深 61393230 完成。A 加深将 Virgo II 纳入两个预算，较紧档留出峰仍为 1。查明中心大量强制 PSF 标记。
- 从 Pegasus IV 原始 B 峰追溯去重失败。修复强对照二项尾概率在 300 饱和的问题，并用 61393180 重扫。修正后 Boötes I 加深 A 排名第 1。
- 96 次条件注入和 21 条 L0 复核完成。最高 C TS 18.97，剔除前三贡献源后各峰 TS ≤ 2.11。下一轮验证加深收益的外推性，另测尺度感知合并。
- 审计 18 份 manifest、各区有效面积、两档阈值留出密度、每次注入的成员计数和主要诊断图。只同步汇总文件、元数据和 PNG。
- Read the latest GPT Pro review and inspected the v1 outputs. Preserved the v1 files and isolated the revised NERSC workspace and scratch peaks.
- Implemented segmented evolutionary loci, branch-specific peak preservation and budgets, position versus DM recovery criteria, candidate groups, C offsets and coadd cutouts. Three focused numerical tests passed.
- Submitted branch-aware Slurm reruns, the 18-source processing audit, paired depth trials and a small real PS1 source probe. The audit found measurable south gr around Leo Minor I and identified Aquarius IV and DELVE 3 as low-special-flag weak comparison objects.
- Ran the branch-aware regression, 26 verified LS manifests, 36+6 depth pairs and an additional six old/new-locus pairs. Local tests covered protected compact solutions, sky groups, alternate strict DM recovery and the RGB-to-HB break.
- Verified 121.805 deg² of new effective footprint with disjoint calibration and evaluation splits. Five real MAST cones were processed as input checks. The first PS1 template parse used DECam field names. Corrected it to gP1/rP1 and verified the probe.
- Inspected three actual C coadd cutouts. A clipped single-brick image of a repeated location was replaced by a WCS-aligned mosaic.
- Shared Slurm partitions went down after the search jobs. Recomputed the final metrics locally from verified scan manifests, the calibration order statistics and only the needed retained/near-benchmark peak hypotheses. Next run a small survey-matched LS/PS1 comparison before expanding.
