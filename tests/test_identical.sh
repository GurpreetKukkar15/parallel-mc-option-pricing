set -e
CC=${CC:-gcc-16}
OMP_SRC=${OMP_SRC:-src/mc_omp.c}
T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT
$CC -O2 -o "$T/serial" src/mc_serial.c -lm
$CC -O2 -fopenmp -o "$T/omp" "$OMP_SRC" -lm


fail=0
total=0
for N in 1 1023 1024 1025 100000 1234567; do
  for seed in 0 12345 4294967295; do
    ref=$("$T/serial" "$N" "$seed" csv)
    for t in 1 2 3 8; do
      for sched in static dynamic,64 guided,64; do
        got=$(OMP_NUM_THREADS=$t OMP_SCHEDULE=$sched "$T/omp" "$N" "$seed" csv 2>/dev/null)
        total=$((total+1))
        if [ "$got" != "$ref" ]; then
          echo "FAIL N=$N seed=$seed threads=$t sched=$sched"
          fail=$((fail+1))
        fi
      done
    done
  done
done
echo "$((total-fail)) of $total passed"
[ "$fail" -eq 0 ]