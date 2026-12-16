#!/bin/sh
# Usage: run_verify.sh MEM_GB LOGNAME [--no-values] MODEL [MODEL ...]
# Runs verify_module.py with a memory cap, nice 19 and single-threaded BLAS.
# stderr goes to logs/err.verify.LOGNAME.txt; prints the JSON lines.
PY=$HOME/.virtualenvs/pydev314/bin/python
DIR=/home/jr/src/git/PyscesToolbox/research_symca
ulimit -v $(($1 * 1024 * 1024))
LOG=$2
shift 2
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLCONFIGDIR="${TMPDIR:-/tmp}/mpl"
mkdir -p "$MPLCONFIGDIR" "$DIR/logs"
cd "$DIR" || exit 1
nice -n 19 "$PY" verify_module.py "$@" 2>"$DIR/logs/err.verify.$LOG.txt" | grep '^{'
