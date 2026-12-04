#include "integration.h"
#include <math.h>

/* SplitMix64 generator, Vigna's public-domain reference algorithm:
 * https://prng.di.unimi.it/splitmix64.c
 * Convert the upper 53 bits to a double in [0,1). */
static double uniform01(uint64_t *state) {
    uint64_t z = (*state += UINT64_C(0x9e3779b97f4a7c15));
    z = (z ^ (z >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94d049bb133111eb);
    z ^= z >> 31;
    return (double)(z >> 11) * 0x1.0p-53;
}

double monte_carlo_1d(Function1D f, double a, double b, size_t N, uint64_t seed) {
    if (!f || N==0) return NAN;
    double sum = 0.0;
    for (size_t i=0; i<N; ++i) {
        double x = a+(b-a)*uniform01(&seed);
        sum += f(x);
    }
    return (b-a)*(sum/(double)N);
}

double monte_carlo_2d(Function2D f, double a, double b, double c, double d, size_t N, uint64_t seed) {
    if (!f || N==0) return NAN;
    double sum = 0.0;
    for (size_t i=0; i<N; ++i) {
        double x = a+(b-a)*uniform01(&seed);
        double y = c+(d-c)*uniform01(&seed);
        sum += f(x,y);
    }
    return (b-a)*(d-c)*(sum/(double)N);
}
