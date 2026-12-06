#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <omp.h>
#include "rng.c"
#include "bs.c"
#define BLOCK 1024

/* The four running totals for one block of paths */
typedef struct {
    double call_sum, call_sumsq;
    double put_sum,  put_sumsq;
} Partial;

/* Simulate block b of an N-path run and return its four totals */
Partial run_block(uint64_t b, uint64_t N, uint64_t base_seed,
                  double S, double K, double r, double sigma, double T) {
    Partial p = {0.0, 0.0, 0.0, 0.0};

    uint64_t first = b * BLOCK;
    uint64_t count = N - first;
    if (count > BLOCK) count = BLOCK;

    uint64_t state = block_seed(base_seed, b);
    double drift = (r - 0.5 * sigma * sigma) * T;
    double vol   = sigma * sqrt(T);

    for (uint64_t i = 0; i < count; i++) {
        double Z    = normal(&state);
        double ST   = S * exp(drift + vol * Z);
        double call = ST > K ? ST - K : 0.0;
        double put  = K > ST ? K - ST : 0.0;
        p.call_sum += call;  p.call_sumsq += call * call;
        p.put_sum  += put;   p.put_sumsq  += put * put;
    }
    return p;
}


int main(int argc, char **argv) {
    double S = 100.0, K = 100.0, r = 0.05, sigma = 0.20, T = 1.0;
    uint64_t N = 100000, seed = 12345;
    int csv = argc > 3 && strcmp(argv[3], "csv") == 0;
    if (argc > 1) N    = strtoull(argv[1], NULL, 10);
    if (argc > 2) seed = strtoull(argv[2], NULL, 10);
    if (N < 1) {
        fprintf(stderr, "usage: %s [N paths >= 1] [seed]\n", argv[0]);
        return 2;
    }
    if (seed >= 4294967296ULL) {
        fprintf(stderr, "seed must be below 2^32 (4294967296)\n");
        return 2;
    }
    uint64_t nblocks = (N + BLOCK - 1) / BLOCK;
    Partial *parts = malloc(nblocks * sizeof(Partial));
    if (parts == NULL) {
        fprintf(stderr, "out of memory\n");
        return 2;
    }
    
    double t0 = omp_get_wtime();                 // <-- new line, before the pragma
    #pragma omp parallel for
    for (uint64_t b = 0; b < nblocks; b++) {
        parts[b] = run_block(b, N, seed, S, K, r, sigma, T);
    }
    double t1 = omp_get_wtime();                 // <-- new line, right after the loop's closing brace
    fprintf(stderr, "threads=%d seconds=%.6f\n", omp_get_max_threads(), t1 - t0);   // <-- new line

    Partial g = {0.0, 0.0, 0.0, 0.0};

    for (uint64_t b = 0; b < nblocks; b++) {
        g.call_sum   += parts[b].call_sum;    g.call_sumsq += parts[b].call_sumsq;
        g.put_sum    += parts[b].put_sum;     g.put_sumsq  += parts[b].put_sumsq;
    }
    free(parts);

    double disc = exp(-r * T);

    double call_m = g.call_sum / N, call_q = g.call_sumsq / N;
    double call_price = disc * call_m;
    double call_se    = disc * sqrt((call_q - call_m * call_m) / N);

    double put_m = g.put_sum / N, put_q = g.put_sumsq / N;
    double put_price = disc * put_m;
    double put_se    = disc * sqrt((put_q - put_m * put_m) / N);

    double call_bs = bs_call(S, K, r, sigma, T);
    double put_bs  = bs_put(S, K, r, sigma, T);
    double call_z  = (call_price - call_bs) / call_se;
    double put_z   = (put_price  - put_bs)  / put_se;

    /* Parity: on every path call*put = 0, so (call-put)^2 = call^2 + put^2 */
    double diff_m  = call_m - put_m;
    double diff_q  = call_q + put_q;
    double diff    = disc * diff_m;
    double diff_se = disc * sqrt((diff_q - diff_m * diff_m) / N);
    double diff_bs = S - K * disc;
    double diff_z  = (diff - diff_bs) / diff_se;
    int ok = fabs(call_z) < 3.0 && fabs(put_z) < 3.0 && fabs(diff_z) < 3.0;

    if (csv) {
        printf("%llu,%llu,%.8f,%.8f,%.8f,%.8f\n", (unsigned long long)N, (unsigned long long)seed,
               call_price, call_se, put_price, put_se);
        return 0;
    }
    printf("N = %llu paths, %llu blocks\n", (unsigned long long)N, (unsigned long long)nblocks);
    printf("call = %.6f  SE = %.6f  BS = %.6f  z = %+.2f\n", call_price, call_se, call_bs, call_z);
    printf("put  = %.6f  SE = %.6f  BS = %.6f  z = %+.2f\n", put_price, put_se, put_bs, put_z);
    printf("C-P  = %.6f  SE = %.6f  S-K*disc = %.6f  z = %+.2f\n", diff, diff_se, diff_bs, diff_z);
    printf("%s\n", ok ? "PASS" : "FAIL");
    return ok ? 0 : 1;
}