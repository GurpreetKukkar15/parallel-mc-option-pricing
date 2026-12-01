# Parallel Monte Carlo Option Pricing (C + OpenMP)

CSCI 596 final project, USC, Fall 2026.

## Problem
An option's fair price is the discounted average of its payoff over all possible future stock prices. Many options have no closed-form price, so the price is estimated by simulating many random price paths and averaging. The simulation is naturally parallel because every path is independent.

## Method
- Price model: geometric Brownian motion, S_T = S0 * exp((r - sigma^2/2) T + sigma * sqrt(T) * Z).
- European call and put: Monte Carlo price with standard error, validated against the Black-Scholes closed form and put-call parity.
- Parallelization: OpenMP. Paths are split into fixed blocks, each with its own seed and partial sums, so results do not depend on the thread count.
- Asian options (no simple closed form for the arithmetic average): priced with a geometric-Asian control variate.
- Scaling measured on a laptop and on USC CARC.

## Expected results
- Black-Scholes at S0=100, K=100, T=1, r=0.05, sigma=0.20: call 10.4506, put 5.5735.
- Monte Carlo within 3 standard errors of Black-Scholes; error shrinking like 1/sqrt(N).
- Speedup and efficiency table for increasing thread counts.
- Measured variance reduction from the Asian control variate.

## Status (updated as the project is built)
| Step | Status |
|------|--------|
| Repo skeleton | done |
| Black-Scholes (bs.c) | not built yet |
| Random numbers (rng.c) | not built yet |
| Serial Monte Carlo (mc_serial.c) | not built yet |
| Convergence plot | not built yet |
| OpenMP version (mc_omp.c) | not built yet |
| Scaling study (laptop and CARC) | not built yet |
| Asian options with control variate | not built yet |
| Option chain and fast repricing | not built yet |
| CUDA, MPI | not planned for the core; only if time allows |

Only measured results will be reported here.
