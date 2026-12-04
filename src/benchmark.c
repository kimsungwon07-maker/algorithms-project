#define _POSIX_C_SOURCE 200809L
#include "integration.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <float.h>
#include <inttypes.h>
#ifdef _WIN32
#include <windows.h>
#else
#include <time.h>
#endif

#define TIME_REPEATS 10u
#define MC_REPEATS 100u
#define TARGET_SECONDS 0.003
#define MAX_BATCH 1048576u
#define BASE_SEED UINT64_C(20261202)
#define GAMMA UINT64_C(0x9e3779b97f4a7c15)

typedef enum { TRAP, SIMPSON, MC } Method;
typedef struct {
    const char *name;
    int dimension;
    Function1D f1;
    Function2D f2;
    long double exact;
} Problem;
typedef struct { size_t count; long double mean, m2; } Stats;
static volatile double sink;
static const char *method_names[]={"trapezoidal","simpson","monte_carlo"};

static void update(Stats *s, long double x) {
    ++s->count;
    long double delta=x-s->mean;
    s->mean += delta/s->count;
    s->m2 += delta*(x-s->mean);
}
static long double sd(Stats s) {
    return s.count>1 ? sqrtl(s.m2/(s.count-1)) : 0.0L;
}
static double now_seconds(void) {
#ifdef _WIN32
    LARGE_INTEGER counter, frequency;
    if (!QueryPerformanceFrequency(&frequency) || !QueryPerformanceCounter(&counter)) {
        fputs("Timer failed\n",stderr); exit(EXIT_FAILURE);
    }
    return (double)counter.QuadPart/(double)frequency.QuadPart;
#else
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC,&t)!=0) { perror("clock_gettime"); exit(EXIT_FAILURE); }
    return (double)t.tv_sec+1e-9*(double)t.tv_nsec;
#endif
}
/* SplitMix64 stream starts spaced 2^32 draws apart. Each accuracy trial
 * uses fewer than 2^32 draws. Distinct starts are not a proof of independence. */
static uint64_t stream_seed(uint64_t stream) {
    return BASE_SEED + GAMMA*(stream<<32);
}
static double integrate(const Problem *p, Method m, size_t size, uint64_t seed) {
    if (p->dimension==1) {
        switch(m) {
            case TRAP: return trapezoidal_1d(p->f1,0,1,size);
            case SIMPSON: return simpson_1d(p->f1,0,1,size);
            case MC: return monte_carlo_1d(p->f1,0,1,size,seed);
        }
    } else {
        switch(m) {
            case TRAP: return trapezoidal_2d(p->f2,0,1,0,1,size);
            case SIMPSON: return simpson_2d(p->f2,0,1,0,1,size);
            case MC: return monte_carlo_2d(p->f2,0,1,0,1,size,seed);
        }
    }
    return NAN;
}
static size_t evaluations(const Problem *p, Method m, size_t size) {
    if(m==MC) return size;
    return p->dimension==1 ? size+1 : (size+1)*(size+1);
}
static double batch_time(const Problem *p, Method m, size_t size,
                         size_t batch, uint64_t first_stream) {
    double start=now_seconds();
    for(size_t i=0;i<batch;++i) {
        /* Volatile write prevents eliminating repeated computations. */
        sink=integrate(p,m,size,stream_seed(first_stream+i));
    }
    return now_seconds()-start;
}
static void measure(FILE *out, const char *suite, const Problem *p, Method m,
                    size_t size, uint64_t case_id) {
    size_t M=evaluations(p,m,size);
    unsigned R=m==MC ? MC_REPEATS : 1;
    Stats estimates={0}, errors={0}, times={0};
    long double sum_sq=0;
    for(unsigned r=0;r<R;++r) {
        double approx=integrate(p,m,size,stream_seed(case_id*128+r));
        if(!isfinite(approx)) { fputs("Non-finite result\n",stderr); exit(EXIT_FAILURE); }
        long double err=fabsl((long double)approx-p->exact);
        update(&estimates,approx); update(&errors,err); sum_sq+=err*err;
    }
    /* Warm-up plus adaptive batching reduces timer resolution problems. */
    uint64_t timing_base=UINT64_C(0x80000000)+case_id*UINT64_C(0x1000000);
    size_t batch=1;
    while(batch<MAX_BATCH) {
        if(batch_time(p,m,size,batch,timing_base)>=TARGET_SECONDS) break;
        batch*=2;
    }
    for(unsigned r=0;r<TIME_REPEATS;++r) {
        double elapsed=batch_time(p,m,size,batch,timing_base+(uint64_t)(r+1)*MAX_BATCH);
        if(elapsed<=0) { fputs("Invalid elapsed time\n",stderr); exit(EXIT_FAILURE); }
        update(&times,elapsed/batch);
    }
    long double rmse=sqrtl(sum_sq/R);
    fprintf(out,"%s,%s,%d,%s,%zu,%zu,%u,%u,%zu,%" PRIu64 ",%" PRIu64
                ",%.18Lg,%.18Lg,%.18Lg,%.18Lg,%.18Lg,%.18Lg,%.18Lg,%.18Lg,%.18Lg\n",
            suite,p->name,p->dimension,method_names[m],size,M,R,TIME_REPEATS,batch,case_id,BASE_SEED,
            p->exact,estimates.mean,errors.mean,errors.mean/fabsl(p->exact),rmse,
            sd(estimates),sd(errors),times.mean,sd(times));
    printf("%-8s %-8s %dD %-12s M=%-7zu MAE=%10.3Le time=%10.3Le s\n",
           suite,p->name,p->dimension,method_names[m],M,errors.mean,times.mean);
}
int main(int argc,char **argv) {
    if(argc>2) { fprintf(stderr,"Usage: %s [output.csv]\n",argv[0]); return EXIT_FAILURE; }
    const char *path=argc==2 ? argv[1] : "benchmark.csv";
    FILE *out=fopen(path,"w");
    if(!out) { perror(path); return EXIT_FAILURE; }
    long double e=expm1l(1.0L);
    Problem problems[]={
        {"exp",1,exp_1d,NULL,e}, {"exp",2,NULL,exp_2d,e*e},
        {"kink",1,kink_1d,NULL,5.0L/18.0L}, {"kink",2,NULL,kink_2d,1.0L/3.0L}
    };
    const size_t baseline1[]={10,100,1000,10000};
    const size_t baseline2[]={10,20,50,100};
    const size_t grid2[]={2,4,6,10,20,50,100,200,500};
    uint64_t id=0;
    fprintf(out,"suite,function,dimension,method,input_size,evaluations,accuracy_repeats,time_repeats,batch_size,case_id,base_seed,exact,mean_estimate,mae,mean_relative_error,rmse,estimate_sd,abs_error_sd,mean_time_s,time_sd_s\n");
    printf("Seed=%" PRIu64 ", DBL_MANT_DIG=%d, LDBL_MANT_DIG=%d\n",BASE_SEED,DBL_MANT_DIG,LDBL_MANT_DIG);
    for(size_t p=0;p<2;++p) {
        for(size_t k=0;k<4;++k) {
            for(Method m=TRAP;m<=MC;++m) {
                size_t size=(p==1 && m!=MC) ? baseline2[k] : baseline1[k];
                measure(out,"baseline",&problems[p],m,size,id++);
            }
        }
    }
    for(size_t p=0;p<4;++p) {
        for(size_t k=0;k<sizeof grid2/sizeof grid2[0];++k) {
            size_t n=grid2[k], M=(n+1)*(n+1);
            for(Method m=TRAP;m<=MC;++m) {
                size_t size=m==MC ? M : (problems[p].dimension==1 ? M-1 : n);
                measure(out,"matched",&problems[p],m,size,id++);
            }
        }
    }
    if(fclose(out)!=0) { perror(path); return EXIT_FAILURE; }
    printf("Saved %" PRIu64 " cases to %s\n",id,path);
    return EXIT_SUCCESS;
}
