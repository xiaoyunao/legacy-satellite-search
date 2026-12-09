#!/bin/bash
# Submit through the CPU shared QoS after binding the input/cache receipt.
set -euo pipefail
umask 077
cd "$SLURM_SUBMIT_DIR"
export LS_SAT_DATA="${LS_SAT_DATA:-$PSCRATCH/legacy-satellite-search}"
export LS_DR11_ROOT="${LS_DR11_ROOT:-/global/cfs/cdirs/cosmo/data/legacysurvey/dr11}"
export PYTHONPATH=src:. MPLBACKEND=Agg OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
test -n "${SLURM_JOB_ID:-}"
test -d "$LS_SAT_DATA/cache"
# One standalone process. No dependency wait, download, global summary lock or fork pool.
python="${LS_CLOSURE_PYTHON:-$LS_SAT_DATA/envs/area-union-20261119/bin/python}"
exec /usr/bin/time -v "$python" -u -m "$@"
