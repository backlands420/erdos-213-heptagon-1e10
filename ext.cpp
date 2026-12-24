// Points P with integer distances a=|PA|, b=|PB| to anchors A,B (|AB|=d), 1<=a,b<=M, nondegenerate triangle,
// and F=(u^2-d^2)(d^2-v^2) = C * square (C = characteristic of the point set, u=a+b, v=a-b).
// Uses squarefree cores: core(u^2-d^2) * core(d^2-v^2) must have core C. Outputs candidate (a,b) pairs.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <unordered_map>
typedef uint64_t u64; typedef unsigned __int128 u128;
std::vector<uint32_t> spf;
void addcore(u64 n, std::vector<std::pair<u64,int>>& f){ while(n>1){u64 p=spf[n];int e=0;while(n%p==0){n/=p;e++;} f.push_back({p,e});}}
u64 coreprod(std::vector<std::pair<u64,int>>& f){ // combine exponents
  std::unordered_map<u64,int> m; for(auto&x:f)m[x.first]+=x.second; u128 c=1; for(auto&x:m) if(x.second&1) c*=x.first; if(c>~0ull){fprintf(stderr,"core overflow\n");exit(1);} return (u64)c;}
int main(int argc,char**argv){u64 d=strtoull(argv[1],0,10),M=strtoull(argv[2],0,10),C=strtoull(argv[3],0,10);
 u64 N=2*M+d+2; spf.assign(N+1,0); for(u64 i=2;i<=N;i++) if(!spf[i]) for(u64 j=i;j<=N;j+=i) if(!spf[j]) spf[j]=i;
 // core of (d^2-v^2)=(d-v)(d+v) for 0<=v<d ; combine with C
 std::unordered_multimap<u64,u64> need; // key = core(C*core(d^2-v^2)) -> v
 for(u64 v=0; v<d; v++){std::vector<std::pair<u64,int>> f; addcore(d-v,f); addcore(d+v,f); addcore(C,f); need.insert({coreprod(f),v});}
 u64 cnt=0;
 for(u64 u=d+1; u<=2*M; u++){std::vector<std::pair<u64,int>> f; addcore(u-d,f); addcore(u+d,f); u64 c=coreprod(f);
   auto r=need.equal_range(c); for(auto it=r.first;it!=r.second;++it){u64 v=it->second; if((u+v)%2) continue;
     u64 a=(u+v)/2,b=(u-v)/2; if(b<1||a>M) continue; // v>=0: a>=b
     printf("%lu %lu\n",a,b); cnt++; if(v>0){printf("%lu %lu\n",b,a);cnt++;}}}
 fprintf(stderr,"pairs %lu\n",cnt);}
