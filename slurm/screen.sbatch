#!/bin/bash
#SBATCH --job-name=screen
#SBATCH --nodes=1
#SBATCH --ntasks=64
#SBATCH --cpus-per-task=1
#SBATCH --time=12:00:00
#SBATCH --exclusive
#SBATCH --hint=nomultithread

# Morris screen of the candidate parameters (parsac/parameters_v1.csv) against all targets, one variant
# (repository on Scylla: /work/rict/l4-e1-parsac; submit from its root):
#   sbatch --export=ALL,VARIANT=v1 slurm/screen.sbatch
# Cost: (51 parameters + 1) x R=10 = 520 sets x 1 station x one 8-year run (~3.5 min on one core here; check on
#   Scylla) = ~110,000 core-s: ~30 min on 63 workers.

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
source slurm/env_scylla.sh

export MPI4PY_FUTURES_MAX_WORKERS=$((SLURM_NTASKS - 1))
export I_MPI_SPAWN=on

W=$((SLURM_NTASKS - 1))
python parsac/screen.py --variant "${VARIANT:?set VARIANT}" --params "${PARAMS:-A}" --r "${R:-10}" \
  --spinup "${SPINUP:-1}" --workers "$W" ${EXTRA:-}
