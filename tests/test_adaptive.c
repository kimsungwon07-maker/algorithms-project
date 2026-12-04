#include "adaptive.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
static size_t calls=0,checks=0;
static double kink(double x){calls++;return fabs(x-1.0/3);}
static double square(double x){calls++;return x*x;}
static double invalid_value(double x){(void)x;return NAN;}
static double line(double x){calls++;return 2*x+1;}
static double root(double x){calls++;return sqrt(x);}
static double bump(double x){calls++;return fmax(0,1-fabs(x-.125)/.02);}
static void check(int yes,const char *what){checks++;if(!yes){fprintf(stderr,"FAIL %s\n",what);exit(1);}}
int main(void){for(int m=HH;m<=AS;m++){calls=0;AdaptiveResult r=adaptive_integrate(line,0,1,1e-8L,10001,m,1,NULL,NULL);check(r.status==AD_OK,"linear status");check(fabsl(r.value-2)<1e-14L,"linear exact");check(r.evaluations==calls,"actual count");check(r.intervals==1,"linear leaf");calls=0;r=adaptive_integrate(kink,0,1,1e-6L,10001,m,1,NULL,NULL);check(r.status==AD_OK,"kink status");check(fabsl(r.value-5.L/18)<=1e-6L,"kink accuracy");check(r.evaluations==calls,"kink reuse");check(r.evaluations==(m==HH?2:4)*r.intervals+1,"count formula");r=adaptive_integrate(exp,0,1,1e-12L,m==HH?3:5,m,1,NULL,NULL);check(r.status==AD_BUDGET,"budget");}
 AdaptiveResult r=adaptive_integrate(root,0,1,1e-6L,100001,HH,-1,NULL,NULL);check(r.status==AD_OK,"concave");check(fabsl(r.value-2.L/3)<=r.error+1e-14L,"HH enclosure");r=adaptive_integrate(root,0,1,1e-6L,100,HH,1,NULL,NULL);check(r.status==AD_INVALID,"wrong shape detected here");r=adaptive_integrate(bump,0,1,1e-6L,10001,AS,0,NULL,NULL);check(r.status==AD_OK&&r.error==0&&fabsl(r.value-.02L)>.01L,"AS blind spot demonstration");check(adaptive_integrate(line,0,1,0,10,HH,1,NULL,NULL).status==AD_INVALID,"invalid tolerance");
 calls=0;r=adaptive_integrate(square,0,1,1.L,3,HH,1,NULL,NULL);
 check(r.status==AD_OK,"refined root status");check(r.evaluations==3&&calls==3,"refined root count");check(fabsl(r.value-5.L/16)<1e-16L,"refined root estimate");check(fabsl(r.error-1.L/16)<1e-16L,"refined root bound");check(r.value-r.error<=1.L/3&&r.value+r.error>=1.L/3,"refined root enclosure");
 for(int m=HH;m<=AS;m++){check(adaptive_integrate(line,0,1,1e-6L,1,m,1,NULL,NULL).status==AD_BUDGET,"initial budget");check(adaptive_integrate(line,1,nextafter(1,2),1e-6L,100,m,1,NULL,NULL).status==AD_STAGNATION,"initial point collapse");check(adaptive_integrate(invalid_value,0,1,1e-6L,100,m,1,NULL,NULL).status==AD_INVALID,"nonfinite samples");}
 printf("PASS: %zu checks (including expected estimator blind spot)\n",checks);}
