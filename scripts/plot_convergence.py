# Convergence plot: typical error of the Monte Carlo price vs number of paths N.
# Run from the repo root:  python3 scripts/plot_convergence.py
import csv
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BS_CALL = 10.450584
BS_PUT = 5.573526

# Read the raw runs and group them by N
runs = {}
with open("results/raw/convergence.csv") as f:
    for row in csv.DictReader(f):
        n = int(row["N"])
        runs.setdefault(n, []).append(row)

Ns = sorted(runs)
rms_call, rms_put, se_call, se_put = [], [], [], []
for n in Ns:
    rows = runs[n]
    err_c = [float(r["call"]) - BS_CALL for r in rows]
    err_p = [float(r["put"]) - BS_PUT for r in rows]
    rms_call.append(math.sqrt(sum(e * e for e in err_c) / len(err_c)))
    rms_put.append(math.sqrt(sum(e * e for e in err_p) / len(err_p)))
    se_call.append(sum(float(r["call_se"]) for r in rows) / len(rows))
    se_put.append(sum(float(r["put_se"]) for r in rows) / len(rows))


def slope(xs, ys):
    """Least-squares slope of log10(y) against log10(x)."""
    lx = [math.log10(x) for x in xs]
    ly = [math.log10(y) for y in ys]
    mx = sum(lx) / len(lx)
    my = sum(ly) / len(ly)
    return sum((a - mx) * (b - my) for a, b in zip(lx, ly)) / sum((a - mx) ** 2 for a in lx)


print("%10s %6s %10s %10s %10s %10s" % ("N", "runs", "RMS call", "SE call", "RMS put", "SE put"))
for i, n in enumerate(Ns):
    print("%10d %6d %10.5f %10.5f %10.5f %10.5f"
          % (n, len(runs[n]), rms_call[i], se_call[i], rms_put[i], se_put[i]))
print("log-log slope of RMS error: call %.3f, put %.3f (theory: -0.5)"
      % (slope(Ns, rms_call), slope(Ns, rms_put)))

# Plot
ref = [rms_call[0] * math.sqrt(Ns[0] / n) for n in Ns]
fig, ax = plt.subplots(figsize=(7, 5))
ax.loglog(Ns, rms_call, "o", label="call: RMS error over 100 seeds")
ax.loglog(Ns, rms_put, "s", label="put: RMS error over 100 seeds")
ax.loglog(Ns, se_call, "-", label="call: mean reported SE")
ax.loglog(Ns, se_put, "-", label="put: mean reported SE")
ax.loglog(Ns, ref, "k--", label="reference ~ 1/sqrt(N)")
ax.set_xlabel("number of paths N")
ax.set_ylabel("error in price")
ax.set_title("Monte Carlo error vs N (European call and put, vs Black-Scholes)")
ax.grid(True, which="both", alpha=0.3)
ax.legend()
fig.tight_layout()

os.makedirs("results/figures", exist_ok=True)
fig.savefig("results/figures/convergence.png", dpi=150)
print("saved results/figures/convergence.png")