#!/bin/sh
# Usage: run_py.sh MEM_GB LOGNAME SCRIPT.py [ARGS ...]
# Runs a research script with a memory cap, nice 19, single-threaded BLAS.
# stderr -> logs/err.LOGNAME.txt; the PySCeS banner is filtered from stdout.
PY=$HOME/.virtualenvs/pydev314/bin/python
DIR=/home/jr/src/git/PyscesToolbox/research_symca_extra
ulimit -v $(($1 * 1024 * 1024))
LOG=$2
shift 2
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLCONFIGDIR="${TMPDIR:-/tmp}/mpl"
mkdir -p "$MPLCONFIGDIR" "$DIR/logs"
cd "$DIR" || exit 1
nice -n 19 "$PY" -u "$@" 2>"$DIR/logs/err.$LOG.txt" | grep --line-buffered -v -E '^\*|^$|available|Matplotlib|^pysces\.|PySCeS|NumPy|datatype|Copyright|Triple|Stellenbosch|LICENCE|cite|sourceforge|^Assimulo|environment'
