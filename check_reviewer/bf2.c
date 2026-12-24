// windowed brute force for huge u: u in [U0,U1), long double filter + exact u128 check
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
typedef unsigned __int128 u128; typedef uint64_t u64;
static int isq(u128 Q){ long double s=sqrtl((long double)Q); u64 q=(u64)s; for(u64 k=(q>2?q-2:0);k<=q+2;k++) if((u128)k*k==Q) return 1; return 0;}
int main(int c,char**v){ long d=atol(v[1]); long M=atol(v[2]); long U0=atol(v[3]),U1=atol(v[4]); int T=atoi(v[5]), id=atoi(v[6]); long C=2002;
 for(long vv=id; vv<d; vv+=T){ long double sg=sqrtl((long double)(d*d-vv*vv)/C);
   long u0=U0; if(u0<d+1)u0=d+1; if((u0-vv)&1) u0++;
   for(long u=u0; u<U1 && u<=2*M; u+=2){ long double w=(long double)u*u-(long double)d*d; long double s=sqrtl(w)*sg; long double fr=s-floorl(s+0.5L);
     if(fabsl(fr)<1e-2L){ u128 F=((u128)u*u-(u128)(d*d))*(u128)(u64)(d*d-vv*vv); if(F%C) continue; if(!isq(F/C)) continue;
        long a=(u+vv)/2,b=(u-vv)/2; if(b<1||a>M) continue; printf("%ld %ld\n",a,b); if(vv) printf("%ld %ld\n",b,a);} } } }
