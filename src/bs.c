#include <stdio.h>
#include <math.h>

/* Standard normal CDF: probability that Z <= x */
double norm_cdf(double x) {
    return 0.5 * erfc(-x / sqrt(2.0));
}

int main(void) {
    double S = 100.0, K = 100.0, r = 0.05, sigma = 0.20, T = 1.0;

    double d1 = (log(S / K) + (r + 0.5 * sigma * sigma) * T) / (sigma * sqrt(T));
    double d2 = d1 - sigma * sqrt(T);

    double disc = exp(-r * T);
    double call = S * norm_cdf(d1) - K * disc * norm_cdf(d2);
    double put  = K * disc * norm_cdf(-d2) - S * norm_cdf(-d1);

    printf("call       = %.6f\n", call);
    printf("put        = %.6f\n", put);
    printf("C - P      = %.6f\n", call - put);
    printf("S - K*disc = %.6f\n", S - K * disc);
    printf("d1 = %.4f\n", d1);
    printf("d2 = %.4f\n", d2);
    return 0;
}