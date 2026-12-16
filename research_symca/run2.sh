#!/bin/sh
# Usage: run2.sh TIMEOUT_S PARALLEL MEM_GB OUTFILE MODEL[,MODEL...] METHOD[,METHOD...]
# Memory-safe benchmark runner: each job is capped with ulimit -v, runs at nice 19 with
# single-threaded BLAS, and appends one JSON line per (model, method) to OUTFILE.
# A relative OUTFILE is placed in results/. Progress logs go to logs/err.MODEL.METHOD.txt.
PY=$HOME/.virtualenvs/pydev314/bin/python
DIR=/home/jr/src/git/PyscesToolbox/research_symca
LOGDIR=$DIR/logs
MEMKB=$(($3 * 1024 * 1024))
case "$4" in
  /*) OUT=$4 ;;
  *) OUT=$DIR/results/$4 ;;
esac
export TO="$1" MEMKB OUT PY DIR LOGDIR
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
# matplotlib cache only: keep it in the (RAM) temp dir, not in the research folder
export MPLCONFIGDIR="${TMPDIR:-/tmp}/mpl"
mkdir -p "$MPLCONFIGDIR" "$LOGDIR" "$DIR/results"
PAR=$2
MODELS=$(echo "$5" | tr ',' ' ')
METHODS=$(echo "$6" | tr ',' ' ')
for m in $MODELS; do
  for k in $METHODS; do
    echo "$m $k"
  done
done | xargs -P "$PAR" -L 1 sh -c '
  ulimit -v "$MEMKB"
  res=$(timeout "$TO" nice -n 19 "$PY" "$DIR/research.py" "$0" "$1" 2>"$LOGDIR/err.$0.$1.txt" | grep "^{")
  if [ -z "$res" ]; then
    res="{\"model\": \"$0\", \"method\": \"$1\", \"status\": \"TIMEOUT/ERROR (see logs/err.$0.$1.txt)\"}"
  fi
  echo "$res" >> "$OUT"
  echo "$res"
'
