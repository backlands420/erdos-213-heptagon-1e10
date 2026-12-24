// points P on the line through vertices 0,1 (P=(x,0), x integer) with all 7 distances integer in [1,M].
// 2d*|P-Qj|^2 = 2d x^2 - 2 x n_j + 2d D0j^2, where n_j = D0j^2 - D1j^2 + d^2 (so x_j = n_j/(2d)).
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
typedef __int128 i128; typedef long long ll;
int issq(i128 t, ll *r){ if(t<0) return 0; long double s=sqrtl((long double)t); ll q=(ll)s; for(ll k=q-2;k<=q+2;k++) if(k>=0 && (i128)k*k==t){*r=k;return 1;} return 0;}
int main(int c,char**v){ ll M=atoll(v[1]); int n=7; ll D[7][7]; FILE*f=fopen(v[2],"r"); for(int i=0;i<49;i++) fscanf(f,"%lld",&D[i/7][i%7]); ll d=D[0][1];
 ll cnt=0,hits=0; int best=0;
 ll x0=c>3?atoll(v[3]):-M, x1=c>4?atoll(v[4]):d+M; for(ll x=x0; x<=x1; x++){ ll a=llabs(x), b=llabs(x-d); if(a<1||b<1||a>M||b>M) continue; cnt++; int ok=2;
   for(int j=2;j<n;j++){ ll nj=D[0][j]*D[0][j]-D[1][j]*D[1][j]+d*d; i128 T=(i128)2*d*x*x-(i128)2*x*nj+(i128)2*d*D[0][j]*D[0][j]; ll r;
     if(T%(2*d)) continue; if(!issq(T/(2*d),&r)) continue; if(r<1||r>M) continue; ok++; }
   if(ok>best)best=ok; if(ok==n){hits++; printf("HIT %lld\n",x);} }
 printf("line positions %lld full hits %lld max integral %d\n",cnt,hits,best);}
