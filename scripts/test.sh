#!/bin/bash

set -ex

export CAPYRXSPACE="$PWD"
export WORKSPACE="$PWD/../workspace"
export PAGESSPACE="$PWD/gh-pages"
mkdir -p "$WORKSPACE"
cd "$WORKSPACE"

cd Cactus

# Somehow /usr/local/lib is not in the search path
export LD_LIBRARY_PATH="/usr/local/lib:$LD_LIBRARY_PATH"
# OpenMPI does not like to run as root (even in a container)
export OMPI_ALLOW_RUN_AS_ROOT=1
export OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1

time ./simfactory/bin/sim --machine="actions-$ACCELERATOR-$REAL_PRECISION" create-run TestJob01_temp_1 --cores 1 --num-threads 2 --testsuite --select-tests=CapyrX
ONEPROC_DIR="$(./simfactory/bin/sim --machine="actions-$ACCELERATOR-$REAL_PRECISION" get-output-dir TestJob01_temp_1)/TEST/sim"

time ./simfactory/bin/sim --machine="actions-$ACCELERATOR-$REAL_PRECISION" create-run TestJob01_temp_2 --cores 2 --num-threads 1 --testsuite --select-tests=CapyrX
TWOPROC_DIR="$(./simfactory/bin/sim --machine="actions-$ACCELERATOR-$REAL_PRECISION" get-output-dir TestJob01_temp_2)/TEST/sim"

# Show all log, output, and error files
echo 'All log files:'
echo '================================================================================'
for logfile in $(find "${ONEPROC_DIR}" "${TWOPROC_DIR}" -name '*.log' -print); do
    echo "Log file $logfile:"
    ls -l "$logfile"
    cat "$logfile"
    echo '================================================================================'
done
echo 'All output files:'
echo '================================================================================'
for outfile in $(find "${ONEPROC_DIR}/../.." "${TWOPROC_DIR}/../.." -name '*.out' -print); do
    echo "Output file $outfile:"
    ls -l "$outfile"
    cat "$outfile"
    echo '================================================================================'
done
echo 'All error files:'
echo '================================================================================'
for errfile in $(find "${ONEPROC_DIR}/../.." "${TWOPROC_DIR}/../.." -name '*.err' -print); do
    echo "Error file $errfile:"
    ls -l "$errfile"
    cat "$errfile"
    echo '================================================================================'
done

status=0
for test_dir in "${ONEPROC_DIR}" "${TWOPROC_DIR}"; do
    log="${test_dir}/summary.log"
    if ! grep -q '^    Number failed            -> 0$' ${log}; then
        echo "FAILURE: ${log}"
        status=1
    fi
done

# Cells of run_checks.sh judged by the independent Python checkers rather than
# against stored references: the outer-boundary cells, and the convergence
# series sized for CI (scripts/convergence.sh runs the full ones)
OUTER_BC_CELLS="
    nan_dirichlet_ghost nan_neumann_ghost_and_interior nan_neumann_interior
    nan_neumann_ghost_overlap nan_neumann_ghost_overlap_order4
    nan_neumann_interior_overlap_order0 nan_neumann_interior_overlap_order1
    nan_neumann_interior_overlap_order2 nan_neumann_interior_overlap_order3
    nan_neumann_interior_overlap_order4 llama_nan_ghost llama_nan_interior
    smooth_z_neumann smooth_z_linextrap smooth_z_none
    smooth_p_neumann smooth_p_linextrap smooth_p_none
    smooth_o_neumann smooth_o_linextrap smooth_o_none"
CONVERGENCE_CELLS="
    conv_it0_cs_40 conv_it0_cs_80 conv_it0_cs_120
    conv_it0_tb06_20 conv_it0_tb06_40 conv_it0_tb06_80
    conv_it0_llama_40 conv_it0_llama_80 conv_it0_llama_120
    conv_it0_tc_40 conv_it0_tc_80 conv_it0_tc_160
    conv_wave_llama_20 conv_wave_llama_40
    llama_smooth_16 llama_smooth_32 llama_smooth_64
    llama_bssn_16 llama_bssn_32"
CHECKS_DIR="${WORKSPACE}/run_checks"
mkdir -p "${CHECKS_DIR}"
(
    cd "${CHECKS_DIR}"
    OMP_NUM_THREADS=2 bash "${CAPYRXSPACE}/CapyrX_TestMultiPatch/scripts/check_cubed_sphere_params.sh" \
        mpiexec -n 1 --bind-to none "${WORKSPACE}/Cactus/exe/cactus_sim"
) || status=1

if ! CACTUS_SIM="${PWD}/exe/cactus_sim" EXE_DIR="${CHECKS_DIR}" \
     CELLS="$(echo ${OUTER_BC_CELLS} ${CONVERGENCE_CELLS})" RANKS=1 MPIEXEC=mpiexec \
     MPI_ARGS='--bind-to none' OMP_NUM_THREADS=2 \
     bash "${CAPYRXSPACE}/CapyrX_TestMultiPatch/scripts/run_checks.sh"; then
    echo 'FAILURE: run_checks.sh outer-boundary and convergence cells'
    for log in "${CHECKS_DIR}"/run_checks_logs/*.check.log; do
        echo "Check log ${log}:"
        cat "${log}"
    done
    status=1
fi

if [ "${status}" -ne 0 ]; then
    echo 'FAILURE'
    exit 1
fi
echo 'SUCCESS'
exit 0
