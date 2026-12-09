# Small DR11 jobs on Perlmutter

Use the committed frozen outputs before requesting another allocation. A completed baseline field and its accepted retry are read-only inputs. The science-closure reader uses `field_cache(..., cache_only=True)` to open the original catalog, WCS mask and provenance without preparing a cache or blocking on `prepare.lock`. Inspect input files and the interpreter before submission. The audit uses the existing scratch geometry environment. Standalone PDF rendering uses the existing project environment with reportlab and pypdf.

Use the `desi` account and the CPU `shared` QoS for short serial or small parallel work. Specify memory, CPUs and walltime explicitly and inspect `scontrol show job` and final `sacct` for adjusted CPU allocation and the billing TRES. Use `shared_interactive` when the batch queue is blocked and a short attended allocation is available. Release it immediately after the commands finish. Keep downloads and transfers on the approved data-transfer path. Do science on the allocated node. See the [NERSC queues and charging policy](https://docs.nersc.gov/jobs/policy/), [CPU shared examples](https://docs.nersc.gov/jobs/examples/#shared), and [DTN restrictions](https://docs.nersc.gov/systems/dtn/#restrictions).

An example that assumes the inputs exist and the controls output path is new:

```bash
# NERSC login node, from the verification revision
work="$PSCRATCH/legacy-satellite-search/runs/v14/science_closure_20261209"
sbatch -A desi -q shared -C cpu -n 1 -c 2 --mem=8G -t 00:15:00 \
  --no-requeue -J ls-closure-controls -o logs/ls-closure-controls-%j.log \
  scripts/v14_closure_cpu.sh scripts.v14_closure_controls "$work/controls"
```

Before submitting, record the largest charge for running, pending and proposed tasks. Include the cost of failures and retries. For the December closure, the total limit is 2 charged CPU node-hours, with 0.25 reserved for delivery and the first measurement capped at 0.25. On Perlmutter the shared estimate for observed allocations is elapsed hours times CPU billing TRES divided by 256 logical CPUs. Record the allocation's physical-memory uplift, accounting evidence and any missing settlement information. CPU process time measures utilization. It does not determine the charge. [NERSC monitoring](https://docs.nersc.gov/jobs/monitoring/)

Field and review calculations are separate from presentation. Keep required numerical inputs ready before requesting CPUs. Bound worker pools by measured per-process and aggregate RSS. Historical extension step OOMs show that a mean or median RSS can miss dense fields. The current closure writes into its own output path and takes no global summary lock. For workflows that publish a shared summary, submit one collector after the inputs are ready. Do not start several collectors that occupy CPUs while waiting on `summary.lock`.

Keep source data and exact membership on NERSC. Copy only aggregate result tables and the user-facing anonymous addendum. Inspect pages in a temporary directory and remove the derived raster previews after acceptance, retaining hashes, manifests and final materials. When a task fails, locate the cause before resubmitting once under the same budget. Record the job ID and the successful output separately.

For storage, check both bytes and inode quota before creating a batch. November extension logs include `Errno 122` as well as OOMs. Use the existing scratch-backed peak writer and depth/source cache. HOME receives small receipts and the private source mapping archive. The December run copies one anonymous addendum to the workstation and reuses the existing 120-page main booklet. Keep the native inputs, accepted footprint and original science provenance under their established paths.

### Post-assessment replay

The private scratch output for this round is `$LS_SAT_DATA/runs/v14/post_review_20261209`. Seal the two filled forms on the workstation with `python scripts/v14_post_intake.py HANDOFF.zip PRIVATE_DIRECTORY`. Transfer only its intake receipt and the two response files to that private scratch directory. The verification revision also needs the already frozen v14 metadata and cache. All science modules below run inside allocated shared CPUs through `bash scripts/v14_closure_cpu.sh scripts.v14_post_MODULE [args]`.

1. Run `review`, then `environment`, to bind the private identities, qualified discovery records, original and late modes, and the two-centre host annotations.
2. Run `photometry pilot 1` before scaling. For the accepted release run `photometry retained 3`, `screen_pool`, `profiles` and `mask`. Use the original coadd mask/coverage and catalog caches.
3. After the retained measurements exist, run `controls`, then `images z` on that saved plan. Run `images gr` after the extra-unit screen has been registered. These access just the contributing sources’ native products. This run observed up to 20 GiB of Slurm step RSS for triage with small worker pools.
4. Run `summary` once the numerical stages finish. Run `pages` once with two rendering workers. For the geometry interpreter, set `LS_POST_PDF_SITE` to the matching project Python 3.13 site-packages with pypdf and ReportLab. Per-page scratch PNGs are removed automatically after embedded-pixel QA. Run `python scripts/v14_post_cards.py PRIVATE_DIRECTORY` against the private aggregate master.
5. Retain the private receipts, measured values and one final PDF/form, export only aggregates to git. See the [science report](../results/v14/post_review_20261209/science_report.md) and [all allocation records](../results/v14/post_review_20261209/resource_ledger.csv).
