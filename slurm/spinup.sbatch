#!/bin/bash
#SBATCH --job-name=L4-spinup
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --time=01:00:00
#SBATCH --hint=nomultithread

# Spin-up restart for one variant (CYCLES one-year cycles per station, stations in parallel; COLD=1 starts from the
# fabm.yaml initial values):
#   sbatch --export=ALL,VARIANT=v1,COLD=1,CYCLES=15 slurm/spinup.sbatch

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
source slurm/env_scylla.sh

export MPI4PY_FUTURES_MAX_WORKERS=$SLURM_NTASKS
export I_MPI_SPAWN=on

python parsac/spinup.py --variant "${VARIANT:?set VARIANT}" --cycles "${CYCLES:-10}" ${COLD:+--cold} --save --jobs "$SLURM_NTASKS"
