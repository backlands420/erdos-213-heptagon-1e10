// Segmented version: candidate (a,b) with u=a+b in [u0,u1), u>d, 1<=b<=a<=M (and the mirror b,a).
// condition: core((u-d)(u+d)) == core(C*core((d-v)(d+v))), v=a-b in [0,d), u≡v (mod 2).
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <unordered_map>
#include <numeric>
typedef uint64_t u64;
static u64 g(u64 a,u64 b){while(b){u64 t=a%b;a=b;b=t;}return a;}
static u64 cm(u64 a,u64 b){u64 x=g(a,b); unsigned __int128 p=(unsigned __int128)(a/x)*(b/x); return p>~0ull?~0ull:(u64)p;} // core of product of two squarefree numbers (saturates; a true match is < 2002*d^2, so saturation cannot hide one)
static u64 core_small(u64 n){u64 c=1;for(u64 p=2;p*p<=n;p++){int e=0;while(n%p==0){n/=p;e++;} if(e&1)c*=p;} return c*n;}
int main(int argc,char**argv){u64 d=strtoull(argv[1],0,10),M=strtoull(argv[2],0,10),C=strtoull(argv[3],0,10),u0=strtoull(argv[4],0,10),u1=strtoull(argv[5],0,10);
 if(u0<d+1)u0=d+1; if(u1>2*M+1)u1=2*M+1;
 std::unordered_multimap<u64,u64> need; for(u64 v=0;v<d;v++) need.insert({cm(core_small(C),cm(core_small(d-v),core_small(d+v))),v});
 u64 top=u1+d; std::vector<u64> P; {u64 r=1; while(r*r<=top)r++; std::vector<char> s(r+1,1); for(u64 i=2;i<=r;i++) if(s[i]){P.push_back(i); for(u64 j=i*i;j<=r;j+=i)s[j]=0;}}
 const u64 SEG=1<<22; u64 cnt=0;
 std::vector<u64> rem(SEG+2*d+2), cor(SEG+2*d+2);
 for(u64 s0=u0; s0<u1; s0+=SEG){u64 s1=std::min(u1,s0+SEG); u64 lo=s0-d, hi=s1+d; u64 L=hi-lo;
  for(u64 i=0;i<L;i++){rem[i]=lo+i;cor[i]=1;}
  for(u64 p:P){ if(p*p>hi) break; u64 st=(lo+p-1)/p*p; for(u64 m=st;m<hi;m+=p){u64 i=m-lo; int e=0; while(rem[i]%p==0){rem[i]/=p;e++;} if(e&1)cor[i]*=p;}}
  for(u64 i=0;i<L;i++) cor[i]*=rem[i]; // leftover prime
  for(u64 u=s0;u<s1;u++){u64 c=cm(cor[u-d-lo],cor[u+d-lo]); auto r=need.equal_range(c);
    for(auto it=r.first;it!=r.second;++it){u64 v=it->second; if((u+v)&1)continue; u64 a=(u+v)/2,b=(u-v)/2; if(b<1||a>M)continue; printf("%lu %lu\n",a,b);cnt++; if(v>0){printf("%lu %lu\n",b,a);cnt++;}}}}
 fprintf(stderr,"pairs %lu\n",cnt);}
