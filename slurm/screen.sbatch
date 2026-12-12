#!/bin/bash
#SBATCH --job-name=screen
#SBATCH --nodes=1
#SBATCH --ntasks=64
#SBATCH --cpus-per-task=1
#SBATCH --time=06:00:00
#SBATCH --exclusive
#SBATCH --hint=nomultithread

# Morris screen of the candidate parameters (CATALOGUE, default parsac/parameters_v2.csv) against all targets, one
# variant (repository on Scylla: /work/rict/l4-e1-parsac; submit from its root):
#   test (4 runs):  sbatch --time=00:40:00 --export=ALL,VARIANT=v4,PARAMS=parsac/screen_test_params.txt,R=1 slurm/screen.sbatch
#                   then  rm -r results/screen_v4 results/screen_v4.results.db
#   screen:         sbatch --export=ALL,VARIANT=v4 slurm/screen.sbatch
# Cost: (65 parameters + 1) x R=10 = 660 sets x one 8-year run from the restart (~4.7 min each on the 2-core test
#   machine) = ~52 core-h: ~50 min on 63 workers if Scylla cores are as fast (allow 2-3x). PARAMS must not
#   contain commas (it travels in --export): use a names file.

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
source slurm/env_scylla.sh
chmod +x parsac/gotm_spinup.sh                      # copies can lose the execute bit (job 16458)

export MPI4PY_FUTURES_MAX_WORKERS=$((SLURM_NTASKS - 1))
export I_MPI_SPAWN=on

W=$((SLURM_NTASKS - 1))
python parsac/screen.py --variant "${VARIANT:?set VARIANT}" --catalogue "${CATALOGUE:-parameters_v2.csv}" --params "${PARAMS:-A}" --r "${R:-10}" \
  --spinup "${SPINUP:-1}" --workers "$W" ${EXTRA:-}
