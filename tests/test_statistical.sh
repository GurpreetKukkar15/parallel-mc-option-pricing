# Checks the serial program's prices against Black-Scholes over 20 fixed seeds.
# The program is deterministic, so a fixed seed list gives the same result every run.
set -e
CC=${CC:-gcc-16}
SRC=${SRC:-src/mc_serial.c}
T=$(mktemp -d)
trap 'rm -rf "$T"' EXIT
$CC -O2 -o "$T/serial" "$SRC" -lm
for seed in $(seq 1 20); do
  "$T/serial" 100000 "$seed" || true
done | awk '
  /^(call|put|C-P)/ {
    k = $1; z = $NF + 0; a = (z < 0 ? -z : z)
    n[k]++; s[k] += z
    if (a > mx[k]) mx[k] = a
  }
  END {
    bad = 0
    split("call put C-P", names, " ")
    for (i = 1; i <= 3; i++) {
      k = names[i]; mean = s[k] / n[k]; am = (mean < 0 ? -mean : mean)
      ok = (n[k] == 20 && mx[k] < 3.5 && am < 0.67)
      printf "%-5s seeds=%d mean z=%+.2f max |z|=%.2f %s\n", k, n[k], mean, mx[k], ok ? "ok" : "FAIL"
      if (!ok) bad++
    }
    exit bad > 0
  }'