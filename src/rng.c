#include <stdio.h>
#include <stdint.h>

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

#ifdef RNG_TEST
int main(void) {
    uint64_t s = 1477776061723855037ULL;
    uint64_t a = splitmix64_next(&s);
    uint64_t b = splitmix64_next(&s);
    uint64_t c = splitmix64_next(&s);

    printf("%llu\n", (unsigned long long)a);
    printf("%llu\n", (unsigned long long)b);
    printf("%llu\n", (unsigned long long)c);
    printf("u1       = %.7f\n", u01(a));
    printf("u2       = %.7f\n", u01(b));
    printf("u01(0)   = %.20g\n", u01(0));
    printf("u01(max) = %.20g\n", u01(UINT64_MAX));
    return 0;
}
#endif