# Parallel Monte Carlo Option Pricing (C + OpenMP)

CSCI 596 final project, USC, Fall 2026. Gurpreet Kukkar.

## Problem

An option's fair price today depends on where the underlying will be at expiry, which nobody knows. Many real contracts, such as Asian options whose payoff depends on the average price along the way, have no exact formula. The practical method is Monte Carlo: simulate many random price paths, compute the payoff on each, average the payoffs and discount them to today. The error shrinks only as 1/sqrt(N), so an accurate premium needs millions of paths, which makes it a natural workload for parallel computing.

For plain European calls and puts an exact formula exists (Black-Scholes). This project uses it only as an answer key, to validate the simulation on cases where the right answer is known before moving to harder contracts.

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
- Scaling study (speedup and efficiency) on my laptop (10 cores) and on USC CARC.
- Next: Asian options with a geometric-Asian control variate, and pricing a whole option chain from one set of paths.

## Expected results

- Simulated premiums within a few standard errors of Black-Scholes (test case: call 10.4506, put 5.5735).
- Error falling as 1/sqrt(N) on a log-log plot.
- Speedup growing with thread count and then flattening.
- Fewer paths needed for the same accuracy with the control variate (to be measured).

## Measured so far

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
| Call | 10.481135 | 0.046662 | 10.450584 | +0.65 |
| Put | 5.577848 | 0.027447 | 5.573526 | +0.16 |
| C - P | 4.903286 | 0.064030 | 4.877058 | +0.41 |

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

## Status

| Step | Item | Status |
|---|---|---|
| 0 | Repo skeleton | done |
| 1 | `src/bs.c` Black-Scholes | done |
| 2 | `src/rng.c` random numbers | done |
| 3 | `src/mc_serial.c` serial Monte Carlo | done |
| 4 | Convergence plot | done |
| 5 | `src/mc_omp.c` OpenMP version | not built yet |
| 6 | Scaling study (laptop and CARC) | not built yet |
| 7 | Asian options with control variate | not built yet |
| 8 | Option chain and fast repricing | not built yet |
| 9 | Final README, tests, fresh-clone check | not built yet |
| - | CUDA, MPI | not planned for the core; only if time allows |

Only measured results will be reported here.