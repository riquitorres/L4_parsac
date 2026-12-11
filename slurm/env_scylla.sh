# Environment for building and running on Scylla. EDIT the module names to the ones Scylla provides
# (module avail gcc cmake netcdf), and the conda location.
    module purge;
    prgenv=igi;
    vprgenv=2024.1;
    module load ${prgenv}/${vprgenv};
    module load ucx/1.16.0.mlx;
    module load hdf5-parallel/1.14.5-${prgenv}-${vprgenv};
    module load netcdf-hdf5parallel/4.9.2-${prgenv}-${vprgenv};
    module load intel_ipp_intel64/latest
# module load gcc cmake netcdf-fortran        # or: intel-oneapi-compilers, ...
# source ~/miniforge3/etc/profile.d/conda.sh
source /scyllapfs/sw/miniforge3/etc/profile.d/conda.sh

# same packages as the Lake Erie environment (environment.yml): reuse it unless CONDA_ENV is set
conda activate "${CONDA_ENV:-lake_erie_parsac}"
export OMP_NUM_THREADS=1
# Intel MPI network: parsac imports mpi4py, which starts MPI even for single-node tools (monitor.py, screen.py,
# --test). On login nodes the default InfiniBand provider (psm3) is not permitted and MPI aborts, so use TCP;
# the MPI traffic of parsac is small. calibrate_mpi.sbatch sets the same.
export FI_PROVIDER=${FI_PROVIDER:-tcp}
export I_MPI_FABRICS=${I_MPI_FABRICS:-shm:ofi}
