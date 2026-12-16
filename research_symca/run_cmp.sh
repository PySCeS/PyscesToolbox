#!/bin/sh
# Usage: run_cmp.sh MODE MODEL [MEM_GB]
# Runs compare_res.py MODE MODEL with a memory cap (default 7 GB), nice 19 and
# single-threaded BLAS. stderr goes to logs/err.MODEL.compare_MODE.txt; prints the JSON line.
PY=$HOME/.virtualenvs/pydev314/bin/python
DIR=/home/jr/src/git/PyscesToolbox/research_symca
MEM=${3:-7}
ulimit -v $((MEM * 1024 * 1024))
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLCONFIGDIR="${TMPDIR:-/tmp}/mpl"
mkdir -p "$MPLCONFIGDIR" "$DIR/logs"
cd "$DIR" || exit 1
nice -n 19 "$PY" compare_res.py "$1" "$2" 2>"$DIR/logs/err.$2.compare_$1.txt" | grep '^{'
