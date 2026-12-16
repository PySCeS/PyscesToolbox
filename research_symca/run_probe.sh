#!/bin/sh
# Usage: run_probe.sh MEM_GB MODEL [MODEL ...]  -- runs moiety_probe.py, stderr to logs/
PY=$HOME/.virtualenvs/pydev314/bin/python
DIR=/home/jr/src/git/PyscesToolbox/research_symca
ulimit -v $(($1 * 1024 * 1024))
shift
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLCONFIGDIR="${TMPDIR:-/tmp}/mpl"
mkdir -p "$MPLCONFIGDIR" "$DIR/logs"
cd "$DIR" || exit 1
nice -n 19 "$PY" moiety_probe.py "$@" 2>"$DIR/logs/err.probe.txt" | grep -v -E '^\*|^$|available|Matplotlib|^pysces\.|PySCeS|NumPy|datatype|Copyright|Triple|Stellenbosch|LICENCE|cite|sourceforge|^Assimulo|environment'
