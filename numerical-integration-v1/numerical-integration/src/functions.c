#include "integration.h"
#include <math.h>
double exp_1d(double x) { return exp(x); }
double exp_2d(double x, double y) { return exp(x+y); }
double kink_1d(double x) { return fabs(x-1.0/3.0); }
double kink_2d(double x, double y) { return fabs(x-y); }
