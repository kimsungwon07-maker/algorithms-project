#include "integration.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static unsigned checks=0;
static void check(int ok, const char *name) {
    ++checks;
    if (!ok) { fprintf(stderr,"FAIL: %s\n",name); exit(EXIT_FAILURE); }
}
static void close_to(double actual,double expected,double tol,const char *name) {
    check(isfinite(actual) && fabs(actual-expected)<=tol,name);
}
static double constant1(double x) { (void)x; return 2.0; }
static double constant2(double x,double y) { (void)x; (void)y; return 2.0; }
static double linear(double x) { return x; }
static double cubic(double x) { return x*x*x; }
static double bilinear(double x,double y) { return x*y; }
static double polynomial2(double x,double y) { return x*x*x*y*y*y; }
static size_t calls;
static double counted1(double x) { ++calls; return x; }
static double counted2(double x,double y) { ++calls; return x+y; }
#define COUNT(expr, expected) do { calls=0; (void)(expr); check(calls==(expected),#expr " count"); } while(0)
int main(void) {
    const size_t n=10, N=100000;
    close_to(trapezoidal_1d(linear,0,1,n),0.5,1e-14,"trap linear");
    close_to(simpson_1d(cubic,0,1,n),0.25,1e-14,"simpson cubic");
    close_to(trapezoidal_2d(bilinear,0,1,0,1,n),0.25,1e-14,"trap bilinear");
    close_to(simpson_2d(polynomial2,0,1,0,1,n),1.0/16,1e-14,"simpson cubic product");
    close_to(trapezoidal_2d(constant2,1,3,-1,2,n),12,1e-12,"trap rectangle");
    close_to(simpson_2d(constant2,1,3,-1,2,n),12,1e-12,"simpson rectangle");
    close_to(monte_carlo_1d(constant1,1,3,N,42),4,1e-14,"MC constant 1D");
    close_to(monte_carlo_2d(constant2,1,3,-1,2,N,42),12,1e-14,"MC constant 2D");
    close_to(monte_carlo_1d(linear,0,1,N,42),0.5,0.005,"MC linear");
    close_to(monte_carlo_2d(bilinear,0,1,0,1,N,42),0.25,0.005,"MC bilinear");
    close_to(trapezoidal_1d(exp_1d,0,1,1000),expm1(1),1e-6,"trap exp");
    close_to(simpson_1d(exp_1d,0,1,100),expm1(1),1e-9,"simpson exp");
    close_to(simpson_2d(exp_2d,0,1,0,1,100),pow(expm1(1),2),1e-8,"simpson exp2");
    check(isnan(simpson_1d(linear,0,1,3)),"simpson odd 1D");
    check(isnan(simpson_2d(bilinear,0,1,0,1,3)),"simpson odd 2D");
    check(isnan(trapezoidal_1d(linear,0,1,0)),"trap zero 1D");
    check(isnan(trapezoidal_2d(bilinear,0,1,0,1,0)),"trap zero 2D");
    check(isnan(simpson_1d(linear,0,1,0)),"simpson zero 1D");
    check(isnan(simpson_2d(bilinear,0,1,0,1,0)),"simpson zero 2D");
    check(isnan(monte_carlo_1d(linear,0,1,0,42)),"MC zero 1D");
    check(isnan(monte_carlo_2d(bilinear,0,1,0,1,0,42)),"MC zero 2D");
    check(monte_carlo_1d(linear,0,1,100,42)==monte_carlo_1d(linear,0,1,100,42),"same seed");
    check(monte_carlo_1d(linear,0,1,100,42)!=monte_carlo_1d(linear,0,1,100,43),"different seed");
    COUNT(trapezoidal_1d(counted1,0,1,n),n+1);
    COUNT(simpson_1d(counted1,0,1,n),n+1);
    COUNT(monte_carlo_1d(counted1,0,1,n,42),n);
    COUNT(trapezoidal_2d(counted2,0,1,0,1,n),(n+1)*(n+1));
    COUNT(simpson_2d(counted2,0,1,0,1,n),(n+1)*(n+1));
    COUNT(monte_carlo_2d(counted2,0,1,0,1,n,42),n);
    printf("PASS: %u checks\n",checks);
    return 0;
}
