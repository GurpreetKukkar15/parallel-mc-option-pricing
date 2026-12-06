#!/bin/bash
# Convergence study: 100 seeds at each N, raw results in results/raw/convergence.csv
# Run from the repo root:  bash scripts/convergence.sh
set -e

CC=${CC:-gcc-16}
$CC -O2 -o /tmp/mc src/mc_serial.c -lm

mkdir -p results/raw
OUT=results/raw/convergence.csv
echo "N,seed,call,call_se,put,put_se" > "$OUT"

for N in 1000 3000 10000 30000 100000 300000 1000000 3000000 10000000; do
    for seed in $(seq 1 100); do
        /tmp/mc "$N" "$seed" csv >> "$OUT"
    done
done

echo "done: $(wc -l < "$OUT") lines in $OUT"