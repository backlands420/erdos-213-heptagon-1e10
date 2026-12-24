// independent brute force: all (u,v), d<u<=2M, 0<=v<d, u≡v mod 2; test (u^2-d^2)(d^2-v^2) = 2002*s^2
// float filter (sqrt) then exact int128 verification. Outputs a b (a>=b) and mirror.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
typedef unsigned __int128 u128; typedef uint64_t u64;
static int isq(u128 Q){ long double s=sqrtl((long double)Q); u64 q=(u64)s; for(u64 k=(q>2?q-2:0);k<=q+2;k++) if((u128)k*k==Q) return 1; return 0;}
int main(int c,char**v){ long d=atol(v[1]); long M=atol(v[2]); long C=2002; int T=atoi(v[3]), id=atoi(v[4]);
 long nf=0;
 for(long vv=id; vv<d; vv+=T){ double G=(double)(d*d-vv*vv); double sg=sqrt(G/C);
   long u0=d+1; if((u0-vv)&1) u0++;
   for(long u=u0; u<=2*M; u+=2){ double w=(double)u*u-(double)d*d; double s=sqrt(w)*sg; double fr=s-floor(s+0.5);
     if(fabs(fr)<1e-4*(1+0*s) ){ nf++;
        u128 F=(u128)(u64)(u*u-d*d)*(u128)(u64)(d*d-vv*vv); if(F%C) continue; if(!isq(F/C)) continue;
        long a=(u+vv)/2,b=(u-vv)/2; if(b<1||a>M) continue; printf("%ld %ld\n",a,b); if(vv) printf("%ld %ld\n",b,a);} } }
 fprintf(stderr,"floatpass %ld\n",nf);}
