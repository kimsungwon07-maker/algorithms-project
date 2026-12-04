#ifndef INTEGRATION_H
#define INTEGRATION_H
#include <stddef.h>
#include <stdint.h>

typedef double (*Function1D)(double);
typedef double (*Function2D)(double, double);

/* n: subdivisions per axis, N: samples. Invalid size/function -> NAN. */
double trapezoidal_1d(Function1D f, double a, double b, size_t n);
double trapezoidal_2d(Function2D f, double a, double b, double c, double d, size_t n);
double simpson_1d(Function1D f, double a, double b, size_t n);
double simpson_2d(Function2D f, double a, double b, double c, double d, size_t n);
double monte_carlo_1d(Function1D f, double a, double b, size_t N, uint64_t seed);
double monte_carlo_2d(Function2D f, double a, double b, double c, double d, size_t N, uint64_t seed);

double exp_1d(double x);
double exp_2d(double x, double y);
double kink_1d(double x);
double kink_2d(double x, double y);
#endif
