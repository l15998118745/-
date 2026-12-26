#!/bin/bash
set -eu
unset PYTHONPATH
export PYTHONNOUSERSITE=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
envdir="${CFRNA_ENV:-${CONDA_PREFIX:?Activate the cfrna environment or set CFRNA_ENV}}"
export LD_LIBRARY_PATH="$envdir/lib:${LD_LIBRARY_PATH:-}" TASK_PYTHON="$envdir/bin/python"
exec bash run.sh "$@"
