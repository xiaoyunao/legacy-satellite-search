# Versioned inputs and evidence

Use the tagged discovery release for the A search. Its `baseline/manifest.json` links terminal receipts, geometry, seed ledger, cutoffs and the field-version dictionary. Candidate science v1 consumes that release and the previous evidence commit `032d0ed156e8bf23a162ed0a1d51493478868904`. The footprint and candidate science have distinct lifecycles.

On Perlmutter, the accepted field caches and original memberships are under the project scratch data root. Work from the existing verification-v7 revision for its historical scan-relative paths and the matching Python environment. The private archive under `$HOME/projects/legacy-satellite-search/private/science_v1_20261209` preserves executed code, the private tables, image/model/residual stamps, exact membership bindings, raw Slurm accounting, model inputs and checksums. Raw survey inputs stay in the native DR11 tree. Archived `members/`, `images/`, `grids/` and `colors/` use the same relative layout as the paths recorded in the science cards.

Use an allocated CPU shared step with the project data environment and `SLURM_SUBMIT_DIR` set to the revision directory. The individual science command is `bash scripts/v14_closure_cpu.sh scripts.MODULE [args]`. The observed allocation sizes and times are in the resource ledger. First stage the original three grade files and receipt-bound earlier evidence; stage the supplied N form as `science_v1_20261209/N_filled.csv`. The following dependencies define the execution order.

| Module | Input or output |
|---|---|
| v15_intake | Bind N form, original two forms, release receipt, previous measurements and fixed pilot/eligible IDs |
| v15_freeze | Check original production and terminal receipts, exact seeds and later C results |
| v15_candidate pilot 2, then v15_candidate joint 5 | Pilot comparison and shared gr background comparison on 81 locations |
| v15_local | Individual eligibility tests, magnitude/depth-matched contamination comparisons and expected bright member fraction |
| v15_entry | Alternative C modes at failed representatives; limited diagnostics on untouched C seeds |
| v15_profiles | Ten joint profiles and expanded native membership diagnostics; requires the matched SDSS template at `sdss.dat` |
| v15_deep_sky | At most 128 nonoverlapping controls on the original matching lattice for each of the ten |
| v15_context | Smooth-host comparison and spectroscopic member/isochrone comparison |
| v15_host_experiment | Registered development, evaluation and known-target replay |
| v15_delivery, then v15_colors | Bound science master, cards, extra passbands, DM profile modes and conditional correlations |
| v15_scope | Locally plot published aggregate size, distance and luminosity values; write literature model strata |

The 7 Gyr track was fetched from Padova CMD 3.9 on 2026-12-09 with the form's default PARSEC 1.2S/COLIBRI tracks, Kroupa IMF, DECam AB, a single age of 7×10⁹ yr and Z=0.0024. Its exact file SHA-256 is `76a30529d86fc0ccc1d02b74bb4807f9bf5355424961d442b4fef11a0ed53d40`. Spectroscopic reference matches use Cerny v1.1 `Phot_RA,Phot_DEC`, one arcsecond and unique DR11 matches. Cerny’s two source lists are not independent random samples of stars. [Fixed-position measurements and input hashes](population.csv)

In the private package, `science_master.csv` retains the original assessment, archived confidence, frozen detector properties, local tests and independent evidence state. `shortlist.csv` contains the parameters, N/k, image diagnostics and remote membership paths. `cards.md` combines ten diagnostic pages and their passband/profile appendix. The original grade order and the complete nonselected denominator remain in the master. Private paths in the rows can be resolved against the archived relative products if a scratch copy expires.

Numerical limits include rounded cutoffs for reporting only, 0.25 mag DM sampling, discrete center/size priors, an assumed 80–100% bright-end classification completeness range in the V model, and finite correlated sky backgrounds. Raw member weights refer to one fixed point-process hypothesis. The expanded conditional parameter estimates do not include free ellipticity, binary fraction, a global trials correction or independent classification.

