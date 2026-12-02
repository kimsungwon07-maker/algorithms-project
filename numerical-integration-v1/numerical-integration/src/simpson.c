#include "integration.h"
#include <math.h>

static double weight(size_t i, size_t n) {
    if (i==0 || i==n) return 1.0;
    return i%2 ? 4.0 : 2.0;
}

double simpson_1d(Function1D f, double a, double b, size_t n) {
    if (!f || n==0 || n%2) return NAN;
    double h = (b-a)/(double)n;
    double sum = f(a)+f(b);
    for (size_t i=1; i<n; ++i)
        sum += weight(i,n)*f(a+i*h);
    return h*sum/3.0;
}

double simpson_2d(Function2D f, double a, double b, double c, double d, size_t n) {
    if (!f || n==0 || n%2) return NAN;
    double hx = (b-a)/(double)n, hy = (d-c)/(double)n;
    double sum = 0.0;
    for (size_t i=0; i<=n; ++i) {
        double x = i==n ? b : a+i*hx;
        double wx = weight(i,n);
        for (size_t j=0; j<=n; ++j) {
            double y = j==n ? d : c+j*hy;
            sum += wx*weight(j,n)*f(x,y);
        }
    }
    return hx*hy*sum/9.0;
}
