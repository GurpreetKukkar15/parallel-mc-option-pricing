#!/bin/bash
# Scaling study: wall time of the parallel loop vs number of threads.
# Run from the repo root:  bash scripts/scaling.sh [N] [reps] [label] [max_threads]
# Example (laptop):        bash scripts/scaling.sh 100000000 5 mac 10
set -e

CC=${CC:-gcc-16}
N=${1:-100000000}
REPS=${2:-5}
LABEL=${3:-mac}
MAXT=${4:-${SLURM_CPUS_PER_TASK:-10}}
BIN=/tmp/mc_omp_$$

$CC -O2 -fopenmp -o "$BIN" src/mc_omp.c -lm

mkdir -p results/raw
OUT=results/raw/scaling_$LABEL.csv
echo "threads,N,rep,seconds" > "$OUT"

for rep in $(seq 1 "$REPS"); do
    for t in $(seq 1 "$MAXT"); do
        sec=$(OMP_NUM_THREADS=$t "$BIN" "$N" 1 csv 2>&1 >/dev/null | sed -n 's/.*seconds=//p')
        echo "$t,$N,$rep,$sec" >> "$OUT"
        sleep "${PAUSE:-2}"
    done
done

rm -f "$BIN"
echo "done: $(wc -l < "$OUT") lines in $OUT"