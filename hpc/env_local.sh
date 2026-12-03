# Environment for building and running SAMS on a plain Linux machine (no module system, no Slurm),
# e.g. a large workstation. Use with:  source hpc/env_local.sh
# Needs on PATH: mpicxx/mpicc/mpirun (any MPI), a C++20 compiler behind mpicxx (GCC 12 or newer),
# HDF5 (h5cc or h5pcc; serial is fine), cmake, pkg-config, python3. PETSc is not needed. NetCDF (the C library and
# netcdf.h, e.g. Debian/Ubuntu libnetcdf-dev) is needed only for the n-level cases (USE_NETCDF=ON).
#
# Settings: SAMS_SCRATCH [$HOME/sams_runs] where the run directories go; MPI_PREFIX [none] an MPI
# installation to put first on PATH (e.g. /opt/openmpi-5.0.8).

if [ -n "${MPI_PREFIX:-}" ]; then
    export PATH=$MPI_PREFIX/bin:$PATH
    export LD_LIBRARY_PATH=$MPI_PREFIX/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
fi
# One MPI rank per core, no OpenMP threads; split the (1D) domain in x only
export OMP_NUM_THREADS=1
export SAMS_DECOMPOSITION=0,1,1
# glibc: keep large freed arrays instead of returning them to the OS every remap sweep
export MALLOC_MMAP_MAX_=0
export MALLOC_TRIM_THRESHOLD_=68719476736
export SAMS_SCRATCH=${SAMS_SCRATCH:-$HOME/sams_runs}

for tool in mpicxx mpirun cmake pkg-config python3; do
    command -v $tool > /dev/null || echo "env_local.sh: WARNING: '$tool' not found" >&2
done
command -v h5pcc > /dev/null || command -v h5cc > /dev/null || echo "env_local.sh: WARNING: no HDF5 (h5cc/h5pcc) on PATH" >&2
pkg-config --exists netcdf 2> /dev/null || command -v nc-config > /dev/null \
    || echo "env_local.sh: note: NetCDF not found (pkg-config netcdf / nc-config): needed only for the n-level cases" >&2
echo "env_local.sh: mpicxx is $(command -v mpicxx) ($(mpicxx --version 2> /dev/null | head -1)); runs go to $SAMS_SCRATCH"
