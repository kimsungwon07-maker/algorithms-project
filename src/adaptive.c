#include "adaptive.h"
#include <math.h>
#include <stdlib.h>
typedef struct { double a,b,v[5]; long double q,e; } Node;
static void push(Node *h,size_t *n,Node v){size_t i=(*n)++;while(i){size_t p=(i-1)/2;if(h[p].e>=v.e)break;h[i]=h[p];i=p;}h[i]=v;}
static Node pop(Node *h,size_t *n){Node r=h[0],v=h[--*n];if(!*n)return r;size_t i=0;while(2*i+1<*n){size_t j=2*i+1;if(j+1<*n&&h[j+1].e>h[j].e)++j;if(h[j].e<=v.e)break;h[i]=h[j];i=j;}h[i]=v;return r;}
static int calc(Node *n,AdaptiveMethod method,int sign){long double w=(long double)n->b-n->a;int count=method==HH?3:5;for(int i=0;i<count;i++)if(!isfinite(n->v[i]))return 0;
 if(method==HH){long double t=w*((long double)n->v[0]+n->v[2])/2,m=w*n->v[1];n->q=(t+3*m)/4;n->e=sign*(t-m)/4;/* Tiny negative gaps may be rounding. Larger negative gaps violate the declared shape locally. */if(n->e<0){if(n->e < -1e-14L*w*(1+fabsl(n->v[0])+fabsl(n->v[1])+fabsl(n->v[2])))return 0;n->e=0;}}
 else {long double s=w*((long double)n->v[0]+4.L*n->v[2]+n->v[4])/6, t=w*((long double)n->v[0]+4.L*n->v[1]+2.L*n->v[2]+4.L*n->v[3]+n->v[4])/12;n->e=fabsl(t-s)/15;n->q=t+(t-s)/15;}
 return isfinite(n->q)&&isfinite(n->e);}
AdaptiveResult adaptive_integrate(Function1D f,double a,double b,long double tol,size_t cap,AdaptiveMethod method,int sign,void (*visit)(Leaf,void*),void *ctx){
 AdaptiveResult r={NAN,NAN,0,0,AD_INVALID}; if(!f||!isfinite(a)||!isfinite(b)||!(a<b)||!isfinite(tol)||tol<=0||(method!=HH&&method!=AS)||(method==HH&&sign!=1&&sign!=-1))return r;
 /* Reject intervals whose width overflows, or whose initial nodes collapse. */
 double width=b-a;if(!isfinite(width))return r;
 size_t initial=method==HH?3:5, step=initial-1;
 double prev=a;for(size_t j=1;j<initial;j++){double x=j==initial-1?b:a+width*((double)j/step);if(!(x>prev)){r.status=AD_STAGNATION;return r;}prev=x;} if(cap<initial){r.status=AD_BUDGET;return r;} size_t max=(cap-initial)/step+1, capacity=max<16?max:16, n=0; if(max>SIZE_MAX/sizeof(Node))return r;
 Node *heap=malloc(capacity*sizeof *heap);if(!heap){r.status=AD_ALLOC;return r;}Node root={.a=a,.b=b};for(size_t j=0;j<initial;j++)root.v[j]=f(j==initial-1?b:a+(b-a)*((double)j/step));r.evaluations=initial;if(!calc(&root,method,sign)){free(heap);return r;}push(heap,&n,root);long double q=root.q,e=root.e;
 while(e>tol){if(n==max){r.status=AD_BUDGET;break;}Node p=heap[0];double m=p.a+(p.b-p.a)/2;double l=p.a+(m-p.a)/2,u=m+(p.b-m)/2;if(!(p.a<l&&l<m&&m<u&&u<p.b)){r.status=AD_STAGNATION;break;}
 if(method==AS){double t1=p.a+(l-p.a)/2,t2=l+(m-l)/2,t3=m+(u-m)/2,t4=u+(p.b-u)/2;if(!(p.a<t1&&t1<l&&l<t2&&t2<m&&m<t3&&t3<u&&u<t4&&t4<p.b)){r.status=AD_STAGNATION;break;}}
 Node x={.a=p.a,.b=m},y={.a=m,.b=p.b};if(method==HH){x.v[0]=p.v[0];x.v[1]=f(l);x.v[2]=p.v[1];y.v[0]=p.v[1];y.v[1]=f(u);y.v[2]=p.v[2];}else{x.v[0]=p.v[0];x.v[1]=f(p.a+(l-p.a)/2);x.v[2]=p.v[1];x.v[3]=f(l+(m-l)/2);x.v[4]=p.v[2];y.v[0]=p.v[2];y.v[1]=f(m+(u-m)/2);y.v[2]=p.v[3];y.v[3]=f(u+(p.b-u)/2);y.v[4]=p.v[4];}r.evaluations+=step;
 if(!calc(&x,method,sign)||!calc(&y,method,sign)){r.status=AD_INVALID;break;}
 if(n==capacity){size_t next=capacity>max/2?max:capacity*2;Node *tmp=realloc(heap,next*sizeof *heap);if(!tmp){r.status=AD_ALLOC;break;}heap=tmp;capacity=next;}
 pop(heap,&n);push(heap,&n,x);push(heap,&n,y);q+=x.q+y.q-p.q;e+=x.e+y.e-p.e;if(e<0)e=0;
 }
 if(e<=tol)r.status=AD_OK;
 r.value=q;r.error=e;r.intervals=n;if(visit)for(size_t i=0;i<n;i++)visit((Leaf){heap[i].a,heap[i].b,heap[i].q,heap[i].e},ctx);free(heap);return r;
}
