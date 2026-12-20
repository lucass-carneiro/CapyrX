#!/bin/bash

# Runs the run_checks.sh cells named in $CELLS with the CI build, at one rank
# and one OpenMP thread per core.

set -ex

export CAPYRXSPACE="$PWD"
export WORKSPACE="$PWD/../workspace"
cd "$WORKSPACE/Cactus"

# Somehow /usr/local/lib is not in the search path
export LD_LIBRARY_PATH="/usr/local/lib:$LD_LIBRARY_PATH"
# OpenMPI does not like to run as root (even in a container)
export OMPI_ALLOW_RUN_AS_ROOT=1
export OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1

CHECKS_DIR="${WORKSPACE}/run_checks"
mkdir -p "${CHECKS_DIR}"
if ! CACTUS_SIM="${PWD}/exe/cactus_sim" EXE_DIR="${CHECKS_DIR}" \
     CELLS="${CELLS:?set CELLS to the run_checks.sh cells to run}" RANKS=1 \
     MPIEXEC=mpiexec MPI_ARGS='--bind-to none' OMP_NUM_THREADS="$(nproc)" \
     bash "${CAPYRXSPACE}/CapyrX_TestMultiPatch/scripts/run_checks.sh"; then
    echo 'FAILURE: run_checks.sh convergence cells'
    for log in "${CHECKS_DIR}"/run_checks_logs/*.check.log; do
        echo "Check log ${log}:"
        cat "${log}"
    done
    exit 1
fi
echo 'SUCCESS'
