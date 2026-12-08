# Scaling plot: speedup and efficiency vs number of threads.
# Run from the repo root:  python3 scripts/plot_scaling.py [label]
# Example:                 python3 scripts/plot_scaling.py mac
import csv
import os
import statistics
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

label = sys.argv[1] if len(sys.argv) > 1 else "mac"
path = "results/raw/scaling_%s.csv" % label

# Read the timings and group them by thread count
times = {}
with open(path) as f:
    for row in csv.DictReader(f):
        times.setdefault(int(row["threads"]), []).append(float(row["seconds"]))

threads = sorted(times)
ticks = threads if len(threads) <= 16 else [t for t in threads if t == 1 or t % 8 == 0]
best = [min(times[t]) for t in threads]
median = [statistics.median(times[t]) for t in threads]
speedup = [best[0] / b for b in best]
speedup_med = [median[0] / m for m in median]
efficiency = [s / t for s, t in zip(speedup, threads)]

print("%7s %5s %9s %9s %9s %9s %10s" % ("threads", "runs", "best s", "median s", "S(best)", "S(med)", "E(best)"))
for i, t in enumerate(threads):
    print("%7d %5d %9.4f %9.4f %9.2f %9.2f %10.2f" % (t, len(times[t]), best[i], median[i], speedup[i], speedup_med[i], efficiency[i]))
# Plot: speedup (left) and efficiency (right)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4))

ax1.plot(threads, speedup, "o-", label="best of runs")
ax1.plot(threads, speedup_med, "s:", alpha=0.5, label="median of runs")
ax1.plot(threads, threads, "k--", label="ideal (speedup = threads)")
ax1.set_xlabel("threads")
ax1.set_ylabel("speedup (1-thread time / time)")
ax1.set_title("Speedup")
ax1.set_xticks(ticks)
ax1.grid(True, alpha=0.3)
ax1.legend()

ax2.plot(threads, efficiency, "o-")
ax2.axhline(1.0, color="k", linestyle="--")
ax2.set_xlabel("threads")
ax2.set_ylabel("efficiency (speedup / threads)")
ax2.set_title("Efficiency")
ax2.set_xticks(ticks)
ax2.set_ylim(0, 1.1)
ax2.grid(True, alpha=0.3)

fig.suptitle("Parallel Monte Carlo, scaling on %s (best of repeated runs)" % label)
fig.tight_layout()

os.makedirs("results/figures", exist_ok=True)
out = "results/figures/scaling_%s.png" % label
fig.savefig(out, dpi=150)
print("saved " + out)