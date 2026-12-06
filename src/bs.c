#include <stdio.h>
#include <math.h>

/* Standard normal CDF: probability that Z <= x */
double norm_cdf(double x) {
    return 0.5 * erfc(-x / sqrt(2.0));
}

/* Black-Scholes price of a European call */
double bs_call(double S, double K, double r, double sigma, double T) {
    double d1 = (log(S / K) + (r + 0.5 * sigma * sigma) * T) / (sigma * sqrt(T));
    double d2 = d1 - sigma * sqrt(T);
    return S * norm_cdf(d1) - K * exp(-r * T) * norm_cdf(d2);
}

/* Black-Scholes price of a European put */
double bs_put(double S, double K, double r, double sigma, double T) {
    double d1 = (log(S / K) + (r + 0.5 * sigma * sigma) * T) / (sigma * sqrt(T));
    double d2 = d1 - sigma * sqrt(T);
    return K * exp(-r * T) * norm_cdf(-d2) - S * norm_cdf(-d1);
}

#ifdef BS_TEST
int main(void) {
    double S = 100.0, K = 100.0, r = 0.05, sigma = 0.20, T = 1.0;
    double call = bs_call(S, K, r, sigma, T);
    double put  = bs_put(S, K, r, sigma, T);
    double disc = exp(-r * T);

    printf("call       = %.6f\n", call);
    printf("put        = %.6f\n", put);
    printf("C - P      = %.6f\n", call - put);
    printf("S - K*disc = %.6f\n", S - K * disc);
    return 0;
}
#endif