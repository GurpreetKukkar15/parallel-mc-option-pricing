# Amdahl fit and accuracy-per-second analysis for the whole-node CARC run.
# Run from the repo root:  python3 scripts/amdahl.py
import csv
import math
import os
import statistics

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

N_SCALING = 100000000   # paths in the scaling runs
N_CONV = 10000000       # path count used to measure the per-path spread

# Best time for each thread count, and the speedup against 1 thread
times = {}
with open("results/raw/scaling_carc64.csv") as f:
    for row in csv.DictReader(f):
        times.setdefault(int(row["threads"]), []).append(float(row["seconds"]))
threads = sorted(times)
best = {p: min(times[p]) for p in threads}
t1 = best[1]
speedup = {p: t1 / best[p] for p in threads}

# Amdahl: 1/S = s + (1 - s)/p, so (1/S - 1/p) = s * (1 - 1/p).
# Least-squares estimate of the serial fraction s from the points p > 1.
def fit_serial(ps):
    num = sum((1 / speedup[p] - 1 / p) * (1 - 1 / p) for p in ps)
    den = sum((1 - 1 / p) ** 2 for p in ps)
    return num / den

def amdahl(s, p):
    return 1 / (s + (1 - s) / p)

s_all = fit_serial([p for p in threads if p > 1])
s_16 = fit_serial([p for p in threads if 1 < p <= 16])
print("Amdahl fit, all thread counts 2-64:  s = %.5f  S(64) = %.2f  ceiling 1/s = %.0f" % (s_all, amdahl(s_all, 64), 1 / s_all))
print("Amdahl fit, thread counts 2-16 only: s = %.5f  predicts S(64) = %.2f" % (s_16, amdahl(s_16, 64)))
print("Measured S(64) = %.2f (prediction from 2-16 is %.1f%% off)" % (speedup[64], 100 * (amdahl(s_16, 64) / speedup[64] - 1)))

# Accuracy per second. SE = sigma_path / sqrt(N); take sigma_path from the convergence runs.
with open("results/raw/convergence.csv") as f:
    ses = [float(r["call_se"]) for r in csv.DictReader(f) if int(r["N"]) == N_CONV]
sigma_path = statistics.mean(ses) * math.sqrt(N_CONV)
t_path = t1 / N_SCALING
print("\ncall price: sigma per path = %.2f, 1 thread = %.1f ns per path" % (sigma_path, t_path * 1e9))

print("\nTime to reach a target standard error of the call price (seconds):")
print("%10s %12s %10s %10s %10s" % ("target SE", "paths", "1 thread", "16 threads", "64 threads"))
for target in (0.01, 0.001, 0.0003):
    n_needed = (sigma_path / target) ** 2
    print("%10g %12.3g %10.3g %10.3g %10.3g" % (target, n_needed, n_needed * t_path / speedup[1],
          n_needed * t_path / speedup[16], n_needed * t_path / speedup[64]))

# Standard error reached in 1 second of run time
se_1s = {p: sigma_path / math.sqrt(speedup[p] / t_path) for p in threads}
print("\nSE reached in 1 second: 1 thread %.5f, 64 threads %.5f (ratio %.1f, speedup %.1f)" % (
    se_1s[1], se_1s[64], se_1s[1] / se_1s[64], speedup[64]))

# Figure: Amdahl fit (left), accuracy reached in 1 second (right)
ticks = [t for t in threads if t == 1 or t % 8 == 0]
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.5))

ax1.plot(threads, [speedup[p] for p in threads], "o", label="measured (best of 5)")
ax1.plot(threads, threads, "k--", label="ideal")
ax1.plot(threads, [amdahl(s_all, p) for p in threads], "-", label="Amdahl fit, s = %.4f" % s_all)
ax1.plot(threads, [amdahl(s_16, p) for p in threads], ":", label="fit on 2-16 threads only")
ax1.set_xlabel("threads")
ax1.set_ylabel("speedup")
ax1.set_title("Speedup against the Amdahl fit")
ax1.set_xticks(ticks)
ax1.grid(True, alpha=0.3)
ax1.legend()

ax2.loglog(threads, [se_1s[p] for p in threads], "o", label="measured speedup")
ax2.loglog(threads, [se_1s[1] / math.sqrt(p) for p in threads], "k--", label="1/sqrt(threads)")
ax2.set_xlabel("threads")
ax2.set_xticks([1, 2, 4, 8, 16, 32, 64])
ax2.set_xticklabels([1, 2, 4, 8, 16, 32, 64])
ax2.set_ylabel("standard error of call price after 1 s")
ax2.set_title("Accuracy reached in one second")
ax2.grid(True, which="both", alpha=0.3)
ax2.legend()

fig.suptitle("Whole-node CARC run: Amdahl fit and accuracy per second")
fig.tight_layout()
os.makedirs("results/figures", exist_ok=True)
fig.savefig("results/figures/amdahl_carc64.png", dpi=150)
print("saved results/figures/amdahl_carc64.png")