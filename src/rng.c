#include <stdio.h>
#include <stdint.h>
#include <math.h>

/* One splitmix64 step: advance the state, return a scrambled 64-bit number */
uint64_t splitmix64_next(uint64_t *state) {
    uint64_t z = (*state += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

/* Turn a 64-bit integer into a uniform double in (0, 1] */
double u01(uint64_t x) {
    return (double)((x >> 11) + 1) / 9007199254740992.0;   /* 2^53 */
}

/* One standard normal draw by Box-Muller (uses two uniforms, keeps the cos part) */
double normal(uint64_t *state) {
    const double two_pi = 6.283185307179586;
    double u1 = u01(splitmix64_next(state));
    double u2 = u01(splitmix64_next(state));
    return sqrt(-2.0 * log(u1)) * cos(two_pi * u2);
}

/* Starting state for block number "block": base_seed plus block shifted left 32 bits, then scrambled by one splitmix64 step. Different base seeds below 2^32 never share a block. */
    uint64_t block_seed(uint64_t base_seed, uint64_t block) {
    uint64_t s = base_seed + (block << 32);
    return splitmix64_next(&s);
}

#ifdef RNG_TEST
int main(void) {
    /* Piece 3: same two integers as the hand example, expect Z = 1.1144517 */
    uint64_t s = 1477776061723855037ULL;
    printf("Z = %.7f\n", normal(&s));

    /* Piece 4: block seeds are reproducible and differ block to block */
    printf("seed(12345,0) = %llu\n", (unsigned long long)block_seed(12345, 0));
    printf("seed(12345,1) = %llu\n", (unsigned long long)block_seed(12345, 1));
    printf("seed(12345,0) again = %llu\n", (unsigned long long)block_seed(12345, 0));

    /* Statistical check: one million normals from block 0 */
    uint64_t st = block_seed(12345, 0);
    int n = 1000000, in1 = 0, in2 = 0;
    double sum = 0.0, sumsq = 0.0;
    for (int i = 0; i < n; i++) {
        double z = normal(&st);
        sum += z;
        sumsq += z * z;
        if (fabs(z) < 1.0) in1++;
        if (fabs(z) < 2.0) in2++;
    }
    double mean = sum / n;
    printf("mean = %.4f\n", mean);
    printf("var  = %.4f\n", sumsq / n - mean * mean);
    printf("P(|Z|<1) = %.4f\n", (double)in1 / n);
    printf("P(|Z|<2) = %.4f\n", (double)in2 / n);
    return 0;
}
#endif