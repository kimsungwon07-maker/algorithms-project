#ifndef ADAPTIVE_H
#define ADAPTIVE_H
#include "integration.h"
typedef enum { HH, AS } AdaptiveMethod;
typedef enum { AD_OK, AD_BUDGET, AD_STAGNATION, AD_INVALID, AD_ALLOC } AdaptiveStatus;
typedef struct { double a,b; long double q,e; } Leaf;
typedef struct { long double value,error; size_t evaluations, intervals; AdaptiveStatus status; } AdaptiveResult;
/* convexity=+1 convex, -1 concave. Caller must establish this property.
   AS ignores convexity. HH bounds hold in exact arithmetic, not interval arithmetic. */
AdaptiveResult adaptive_integrate(Function1D f,double a,double b,long double tol,size_t cap,AdaptiveMethod method,int convexity,void (*visit)(Leaf,void*),void *ctx);
#endif
