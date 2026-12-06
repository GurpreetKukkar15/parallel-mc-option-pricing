#!/bin/bash
# Scaling study: wall time of the parallel loop vs number of threads.
# Run from the repo root:  bash scripts/scaling.sh [N] [reps] [label] [max_threads]
# Example (laptop):        bash scripts/scaling.sh 100000000 5 mac 10
set -e

CC=${CC:-gcc-16}
N=${1:-100000000}
REPS=${2:-5}
LABEL=${3:-mac}
MAXT=${4:-10}

$CC -O2 -fopenmp -o /tmp/mc_omp src/mc_omp.c -lm

mkdir -p results/raw
OUT=results/raw/scaling_$LABEL.csv
echo "threads,N,rep,seconds" > "$OUT"

for rep in $(seq 1 "$REPS"); do
    for t in $(seq 1 "$MAXT"); do
        sec=$(OMP_NUM_THREADS=$t /tmp/mc_omp "$N" 1 csv 2>&1 >/dev/null | sed -n 's/.*seconds=//p')
        echo "$t,$N,$rep,$sec" >> "$OUT"
        sleep "${PAUSE:-2}"
    done
done

echo "done: $(wc -l < "$OUT") lines in $OUT"