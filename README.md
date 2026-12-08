# Parallel Monte Carlo Option Pricing (C + OpenMP)

CSCI 596 final project, USC, Fall 2026. Gurpreet Kukkar.

## Problem

An option's fair price today depends on where the underlying will be at expiry, which nobody knows. Many real contracts, such as Asian options whose payoff depends on the average price along the way, have no exact formula. The practical method is Monte Carlo: simulate many random price paths, compute the payoff on each, average the payoffs and discount them to today. The error shrinks only as 1/sqrt(N), so an accurate premium needs millions of paths, which makes it a natural workload for parallel computing.

For plain European calls and puts an exact formula exists (Black-Scholes). This project uses it as an answer key, to validate the simulation on a case where the right answer is known.

## Method

Terminal price from geometric Brownian motion in one step, where $Z$ is a standard normal draw:

$$S_T = S_0 \exp\left(\left(r - \tfrac{\sigma^2}{2}\right)T + \sigma\sqrt{T}\cdot Z\right)$$

$Z$ comes from two uniform draws $U_1, U_2$ by Box-Muller:

$$Z = \sqrt{-2\ln U_1}\cdot\cos(2\pi U_2)$$

Payoffs are $\max(S_T-K,0)$ for a call and $\max(K-S_T,0)$ for a put. With payoffs $x_i$ over $N$ paths, let $m$ be their mean and $q$ the mean of their squares:

$$m = \frac{1}{N}\sum_{i=1}^{N} x_i \qquad q = \frac{1}{N}\sum_{i=1}^{N} x_i^{2}$$

The premium is the discounted mean payoff, and the standard error comes from the same two sums:

$$\text{premium} = e^{-rT}\cdot m \qquad \mathrm{SE} = e^{-rT}\cdot\sqrt{\frac{q-m^{2}}{N}}$$

- Validation: the simulated premium must lie within 3 standard errors of Black-Scholes and satisfy put-call parity within statistical error.
- OpenMP: paths are cut into fixed blocks of 1,024. Each block has its own seed and its own partial sums, combined in a fixed order, so the result is identical at any thread count.
- Seeds: block `b` starts from the scrambled value of `base_seed + 2^32 * b`, so two different (base seed, block) pairs never share a seed as long as the base seed is below 2^32. The program rejects larger seeds. Use well-separated base seeds for repeated runs.
- Scaling study (speedup and efficiency) on my laptop (10 cores: 4 fast and 6 efficiency) and on USC CARC.

## Results

Black-Scholes reference (`src/bs.c`), test case S0 = 100, K = 100, T = 1, r = 0.05, sigma = 0.20:

| Quantity | Value |
|---|---|
| Call | 10.450584 |
| Put | 5.573526 |
| C - P | 4.877058 |
| S - K e^(-rT) | 4.877058 |

Put-call parity holds exactly for the formula. Build and run: `gcc-16 -O2 -DBS_TEST -o /tmp/bs src/bs.c -lm && /tmp/bs` (tested with Homebrew gcc on macOS).

Serial Monte Carlo (`src/mc_serial.c`), same test case, N = 100,000 paths, seed 12345:

| Quantity | Simulated | SE | Black-Scholes | z |
|---|---|---|---|---|
| Call | 10.498411 | 0.046842 | 10.450584 | +1.02 |
| Put | 5.578604 | 0.027354 | 5.573526 | +0.19 |
| C - P | 4.919807 | 0.064138 | 4.877058 | +0.67 |

Everything is within 3 standard errors. Simulated put-call parity holds within statistical error, not exactly. Build and run: `gcc-16 -O2 -o /tmp/mc src/mc_serial.c -lm && /tmp/mc [N] [seed]`.

Convergence study (`scripts/convergence.sh`, `scripts/plot_convergence.py`): 100 seeds (1 to 100) at each of nine path counts from 1,000 to 10,000,000, same test case. The typical error (root-mean-square over the 100 seeds, against Black-Scholes) falls as 1/sqrt(N): the fitted log-log slope is -0.501 for the call and -0.507 for the put, against a theoretical -0.5. The typical error also matches the standard error the program reports (RMS error divided by mean reported SE is between 0.86 and 1.10 in all 18 rows, within the noise expected from 100 repeats).

| N | RMS error, call | mean SE, call | RMS error, put | mean SE, put |
|---|---|---|---|---|
| 1,000 | 0.477 | 0.466 | 0.251 | 0.273 |
| 10,000 | 0.135 | 0.147 | 0.0914 | 0.0864 |
| 100,000 | 0.0424 | 0.0466 | 0.0276 | 0.0274 |
| 1,000,000 | 0.0128 | 0.0147 | 0.00771 | 0.00866 |
| 10,000,000 | 0.00469 | 0.00465 | 0.00235 | 0.00274 |

![Monte Carlo error versus number of paths](results/figures/convergence.png)

Raw runs are in `results/raw/convergence.csv`. Reproduce with `bash scripts/convergence.sh && python3 scripts/plot_convergence.py` (needs Python 3 with matplotlib).

Statistical test (`tests/test_statistical.sh`, part of `make test`): the serial program is run on 20 fixed seeds (1 to 20) with N = 100,000, and the z-scores it prints for the call, the put and the parity difference C - P are collected. The test fails if any single |z| is 3.5 or more, or if the mean z over the 20 seeds is more than 0.67 from zero (3 standard errors of a mean of 20 z-scores, 3/sqrt(20)). The seeds are fixed and the program is deterministic, so the result is the same on every run. Result:

| Quantity | Mean z over 20 seeds | Largest \|z\| |
|---|---|---|
| Call | +0.08 | 2.58 |
| Put | +0.02 | 2.91 |
| C - P | +0.05 | 2.88 |

To check that the test can fail, I edited the drift line of a scratch copy of `src/mc_serial.c`. Dropping the `- 0.5 * sigma * sigma` term gave mean z of about +27 for the call and the test failed. Adding 0.001 to the drift (call price high by about 1.4 standard errors) failed all three quantities. Adding 0.0003 (about 0.5 standard errors) passed, so at this N and seed count the test detects an average bias of roughly 0.7 standard errors or more, and nothing smaller.

OpenMP version (`src/mc_omp.c`): the block loop runs with `#pragma omp parallel for`, each block writes its own partial sums, and the sums are added in block order afterwards. The loop uses `schedule(runtime)`, so the schedule is chosen with the `OMP_SCHEDULE` environment variable; if it is unset, the default is static. The printed result (to the 8 decimals the program prints) is identical to the serial program in an automated test of 216 cases: 6 path counts (1; 1,023; 1,024; 1,025; 100,000; 1,234,567) times 3 seeds (0; 12345; 4,294,967,295) times 4 thread counts (1, 2, 3, 8) times 3 schedules (`static`, `dynamic,64`, `guided,64`). To check that the test can fail, I made a copy of the program that skips the last block; all 216 comparisons failed. Manual checks at 1, 4 and 10 threads for N = 1,000,000 and N = 50,000,000 also matched. Build and run: `gcc-16 -O2 -fopenmp -o /tmp/mc_omp src/mc_omp.c -lm && OMP_NUM_THREADS=4 /tmp/mc_omp [N] [seed]`. Timing of the parallel loop (wall clock) is printed to stderr.

Scaling on my laptop (`scripts/scaling.sh`, `scripts/plot_scaling.py`): N = 100,000,000 paths, seed 1, 5 runs per thread count, median time. MacBook Air with an Apple M5 (10 threads: 4 fast cores and 6 efficiency cores, no fan), plugged in, gcc-16 with `-O2 -fopenmp`, OpenMP default schedule (the loop had no schedule clause, which GCC treats as static). A first sweep was discarded because the laptop was at 3% battery and the runs at 8 to 10 threads were slow and erratic; the sweep below is a rerun with the repeats interleaved across thread counts and a 2 second pause between runs.

| Threads | Median time (s) | Speedup | Efficiency |
|---|---|---|---|
| 1 | 1.996 | 1.00 | 1.00 |
| 2 | 1.033 | 1.93 | 0.97 |
| 3 | 0.701 | 2.85 | 0.95 |
| 4 | 0.562 | 3.55 | 0.89 |
| 5 | 0.485 | 4.11 | 0.82 |
| 6 | 0.431 | 4.63 | 0.77 |
| 7 | 0.387 | 5.15 | 0.74 |
| 8 | 0.355 | 5.63 | 0.70 |
| 9 | 0.328 | 6.08 | 0.68 |
| 10 | 0.329 | 6.07 | 0.61 |

![Speedup and efficiency versus threads on the laptop](results/figures/scaling_mac.png)

The figure shows the best of the runs (solid line) and the median (dotted line); the table above uses medians.

Efficiency falls steadily from 0.97 at 2 threads to 0.61 at 10; there is no sharp break at 4 threads. Speedup reaches about 6.1 at 9 and 10 threads. The chip has 4 fast and 6 efficiency cores, but I did not measure which cores the threads ran on, so the cause of the decline is untested. Raw timings are in `results/raw/scaling_mac.csv`. Reproduce with `bash scripts/scaling.sh 100000000 5 mac 10 && python3 scripts/plot_scaling.py mac`.

### Static versus dynamic schedule on the laptop

Same setup, but with `OMP_SCHEDULE="dynamic,64"` (threads take 64 blocks at a time as they become free). This sweep was stopped early: it has 4 runs per thread count from 2 to 10 threads (5 at 1 thread), not 5. Median times:

| Threads | Static (s) | Dynamic,64 (s) |
|---|---|---|
| 1 | 1.996 | 1.994 |
| 2 | 1.033 | 1.038 |
| 4 | 0.562 | 0.568 |
| 6 | 0.431 | 0.433 |
| 8 | 0.355 | 0.356 |
| 9 | 0.328 | 0.330 |
| 10 | 0.329 | 0.323 |

![Dynamic,64 scaling on the laptop](results/figures/scaling_mac_dyn64.png)

The two schedules are within 2% everywhere (speedup at 10 threads: 6.07 static, 6.18 dynamic). So the slower-than-linear laptop scaling is not caused by unequal shares of work under the static schedule. Raw timings are in `results/raw/scaling_mac_dyn64.csv`. Reproduce with `OMP_SCHEDULE="dynamic,64" bash scripts/scaling.sh 100000000 5 mac_dyn64 && python3 scripts/plot_scaling.py mac_dyn64`.

### Scaling on CARC (1 to 16 threads)

Job 15892384 on USC CARC Discovery: partition `main`, 1 task with 16 CPUs and 4 GB, on node a01-19 (AMD EPYC 7513, 32 cores per socket, 2 sockets, 64 CPUs, 1 thread per core), gcc 13.3.0 with `-O2 -fopenmp`, default (static) schedule. N = 100,000,000 paths, seed 1, 5 runs per thread count, no pause between runs. The node was shared with other users' jobs (`--exclusive` was not used).

Some runs were disturbed. In 13 of the 80 runs, the time was within 6% of the 2-thread time although 3 to 15 threads were used (in repeat 5, every run from 3 to 11 threads took 2.5 to 2.8 s). I did not find the cause; other jobs on the shared node are my guess, not something I verified. Because disturbance can only add time, the table uses the best of the 5 runs for speedup and efficiency, and also lists the median. The median is not reliable at 9, 10, 11 and 14 threads.

| Threads | Best time (s) | Median time (s) | Speedup (best) | Efficiency (best) | Speedup (median) |
|---|---|---|---|---|---|
| 1 | 5.437 | 5.443 | 1.00 | 1.00 | 1.00 |
| 2 | 2.725 | 2.729 | 2.00 | 1.00 | 1.99 |
| 3 | 1.819 | 1.839 | 2.99 | 1.00 | 2.96 |
| 4 | 1.363 | 1.372 | 3.99 | 1.00 | 3.97 |
| 5 | 1.108 | 1.141 | 4.91 | 0.98 | 4.77 |
| 6 | 0.924 | 0.934 | 5.88 | 0.98 | 5.83 |
| 7 | 0.792 | 0.799 | 6.87 | 0.98 | 6.81 |
| 8 | 0.705 | 0.713 | 7.71 | 0.96 | 7.64 |
| 9 | 0.629 | 0.945 | 8.65 | 0.96 | 5.76 |
| 10 | 0.570 | 1.059 | 9.53 | 0.95 | 5.14 |
| 11 | 0.517 | 0.758 | 10.52 | 0.96 | 7.18 |
| 12 | 0.481 | 0.486 | 11.30 | 0.94 | 11.19 |
| 13 | 0.446 | 0.448 | 12.19 | 0.94 | 12.14 |
| 14 | 0.425 | 0.534 | 12.79 | 0.91 | 10.20 |
| 15 | 0.560 | 0.576 | 9.71 | 0.65 | 9.46 |
| 16 | 0.551 | 0.567 | 9.87 | 0.62 | 9.61 |

![Speedup and efficiency versus threads on CARC](results/figures/scaling_carc16.png)

Up to 14 threads the best-of-5 speedup is close to linear (12.79 at 14 threads, efficiency 0.91). At 15 and 16 threads it drops to 9.71 and 9.87, and the drop appears in every repeat that was not disturbed (0.55 to 0.65 s, against 0.43 s at 14 threads), so it is not noise from a single run. I do not know why. The speedup implies a non-parallel fraction (Karp-Flatt metric) of 0.001 to 0.007 for 2 to 14 threads and about 0.04 at 15 and 16 threads; a fixed serial fraction would not jump like that, so something other than serial code is involved (the whole-node run below does not show the drop). Raw timings are in `results/raw/scaling_carc16.csv`.

One CARC core is slower than one laptop core on this program: 1 thread takes 5.44 s on CARC and 2.0 s on the laptop (the compilers also differ, gcc 13.3 against gcc-16, so this compares the two systems and not just the chips). The laptop with 10 threads (0.33 s) is faster than CARC with 14 threads (0.43 s).

### Static versus dynamic schedule on CARC (inconclusive)

Job 15894223, same settings as above but on node a04-05 (the same CPU model), with `OMP_SCHEDULE=static` and then `OMP_SCHEDULE=dynamic,64` in one job (`scripts/carc_sched.sbatch`), 5 runs each, 1 to 16 threads. Up to 7 threads the two schedules and the first job agree (for example 4.0 at 4 threads for both). From 8 threads upward the runs were clearly disturbed: 48 of the 80 runs at 9 to 16 threads (both schedules together) took 0.65 to 0.78 s whatever the thread count. Best-of-5 speedups at 13 to 16 threads were 8.2, 8.7, 9.5 and 10.2 for static and 12.2, 11.8, 11.2 and 11.1 for dynamic,64, but the medians do not differ consistently (0.77, 0.72, 0.68, 0.59 s for static; 0.65, 0.74, 0.67, 0.73 s for dynamic), and each best-of-5 value rests on a single run. I draw no conclusion about whether dynamic scheduling helps at 15 and 16 threads. Raw timings are in `results/raw/scaling_carc16_static.csv` and `results/raw/scaling_carc16_dynamic.csv`.

### Scaling on CARC (1 to 64 threads, whole node)

Job 15892385 on USC CARC Discovery: node b09-20 (AMD EPYC 7513, 2 sockets, 64 CPUs, 1 thread per core), with all 64 CPUs of the node allocated to the job, gcc 13.3.0 with `-O2 -fopenmp`, default (static) schedule. N = 100,000,000 paths, seed 1, 5 runs per thread count for every thread count from 1 to 64. These are the same settings as job 15892384; the job's output file records the node, CPU and compiler but not the git commit.

| Threads | Best time (s) | Median time (s) | Speedup (best) | Efficiency (best) | Speedup (median) |
|---|---|---|---|---|---|
| 1 | 5.431 | 5.440 | 1.00 | 1.00 | 1.00 |
| 2 | 2.715 | 2.718 | 2.00 | 1.00 | 2.00 |
| 4 | 1.360 | 1.361 | 3.99 | 1.00 | 4.00 |
| 8 | 0.684 | 0.688 | 7.94 | 0.99 | 7.91 |
| 16 | 0.344 | 0.345 | 15.79 | 0.99 | 15.75 |
| 24 | 0.230 | 0.232 | 23.59 | 0.98 | 23.47 |
| 32 | 0.175 | 0.175 | 31.10 | 0.97 | 31.02 |
| 40 | 0.140 | 0.141 | 38.71 | 0.97 | 38.61 |
| 48 | 0.117 | 0.118 | 46.50 | 0.97 | 46.28 |
| 56 | 0.1015 | 0.1023 | 53.49 | 0.96 | 53.18 |
| 64 | 0.0902 | 0.0928 | 60.25 | 0.94 | 58.63 |

![Speedup and efficiency versus threads on a whole CARC node](results/figures/scaling_carc64.png)

Speedup is close to linear all the way to 64 threads: 60.25 at 64 threads (efficiency 0.94) from the best of 5 runs, 58.63 from the median. Efficiency stays at or above 0.92 for every thread count from 2 to 64 (lowest: 0.92 at 61 and 62 threads). The runs were quiet: for 61 of 64 thread counts the slowest of the 5 runs was within 3% of the fastest, and the largest gap was 4.2% (13 threads). The implied non-parallel fraction (Karp-Flatt metric) is about 0.001 at 8, 32 and 64 threads. The timer covers only the parallel loop, so this is not literal serial code; it is whatever keeps the loop from scaling perfectly.

The drop at 15 and 16 threads seen in the 1 to 16 thread job above does not appear here (14.82 at 15 threads, 15.79 at 16). So that drop came from how the earlier job ran (16 CPUs allocated, 16 threads, shared node) and not from the program itself. I did not find out what exactly caused it. This run used only the static schedule. With 64 threads the program runs the 100,000,000-path case in 0.090 s, about 3.6 times faster than the laptop at 10 threads (0.33 s). Raw timings are in `results/raw/scaling_carc64.csv` and the job's output (node, CPU, compiler) in `results/raw/carc_15892385.out`. The timings came from `scripts/carc_scaling.sbatch` submitted with 64 CPUs per task (`sbatch --cpus-per-task=64 scripts/carc_scaling.sbatch`). Make the figure with `python3 scripts/plot_scaling.py carc64`.

### Amdahl fit and accuracy per second (CARC whole node)

`scripts/amdahl.py` uses the best-of-5 speedups from the 1 to 64 thread run above. Amdahl's law says S(p) = 1 / (s + (1 - s)/p), where s is the part of the run time that does not speed up; the script estimates s by least squares on (1/S - 1/p) = s (1 - 1/p) over p = 2 to 64.

| Fit | s | Predicted S(64) | Measured S(64) |
|---|---|---|---|
| Thread counts 2 to 64 | 0.00079 | 60.97 | 60.25 |
| Thread counts 2 to 16 only | 0.00067 | 61.42 | 60.25 |

The fit on 2 to 16 threads alone predicts the 64-thread speedup 1.9% too high, so the scaling from 16 to 64 threads was predictable from the small runs. If the fit held beyond 64 threads, the ceiling 1/s would be about 1,270; I did not test beyond 64. As above, the timer covers only the parallel loop, so s is whatever keeps the loop from scaling perfectly, not literal serial code.

![Amdahl fit and accuracy per second on a whole CARC node](results/figures/amdahl_carc64.png)

Accuracy per second. The standard error is SE = sigma / sqrt(N), where sigma is the spread of the discounted call payoff on one path. I took sigma = 14.72 from the mean reported call SE at N = 10,000,000 in the convergence runs (100 seeds), and 54.3 ns per path from the best 1-thread time (5.431 s for 100,000,000 paths). Time to reach a target standard error of the call price, computed from those two numbers and the measured speedup (these times were not timed directly, and the 64-thread values at small N assume the speedup measured at N = 100,000,000 still holds):

| Target SE | Paths needed | 1 thread (s) | 16 threads (s) | 64 threads (s) |
|---|---|---|---|---|
| 0.01 | 2.17e6 | 0.118 | 0.0075 | 0.0020 |
| 0.001 | 2.17e8 | 11.8 | 0.745 | 0.195 |
| 0.0003 | 2.41e9 | 131 | 8.28 | 2.17 |

In one second of run time, 64 threads process about 60 times as many paths as 1 thread, but the standard error only falls from 0.00343 to 0.00044, a factor of 7.8. That is the 1/sqrt(N) law: a 60-fold speedup buys a bit less than 8-fold accuracy. Reproduce with `python3 scripts/amdahl.py`.

### Build and test

```
make                      # builds mc_serial and mc_omp (gcc-16 by default)
make test                 # the 216-case identity test, then the statistical test
make clean
make CC=gcc test          # on CARC: module load gcc/13.3.0 first
```

## Limitations

- The 1 to 16 thread CARC runs were on shared nodes (`--exclusive` was not used) and some were disturbed; the 1 to 64 thread run used all 64 CPUs of one node but only the static schedule.
- The laptop `dynamic,64` sweep has 4 runs per thread count, not 5.
- Only European calls and puts with one-step geometric Brownian motion are priced.
