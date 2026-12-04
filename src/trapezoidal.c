#include "integration.h"
#include <math.h>

double trapezoidal_1d(Function1D f, double a, double b, size_t n) {
    if (!f || n == 0 || n == SIZE_MAX) return NAN;
    double h = (b-a)/(double)n;
    double sum = (f(a)+f(b))/2.0;
    for (size_t i=1; i<n; ++i)
        sum += f(a+i*h);
    return h*sum;
}

double trapezoidal_2d(Function2D f, double a, double b, double c, double d, size_t n) {
    if (!f || n == 0 || n == SIZE_MAX) return NAN;
    double hx = (b-a)/(double)n, hy = (d-c)/(double)n;
    double sum = 0.0;
    for (size_t i=0; i<=n; ++i) {
        double x = i==n ? b : a+i*hx;
        double wx = (i==0 || i==n) ? 0.5 : 1.0;
        for (size_t j=0; j<=n; ++j) {
            double y = j==n ? d : c+j*hy;
            double wy = (j==0 || j==n) ? 0.5 : 1.0;
            sum += wx*wy*f(x,y);
        }
    }
    return hx*hy*sum;
}
