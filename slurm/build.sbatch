#!/bin/bash
#SBATCH --job-name=gotm-build
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --time=00:30:00

# Build GOTM on Scylla
#   sbatch slurm/build.sbatch   (from the repository root; or just run  bash build.sh  on a login node)

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
source slurm/env_scylla.sh

NPROC=$SLURM_NTASKS bash build.sh
