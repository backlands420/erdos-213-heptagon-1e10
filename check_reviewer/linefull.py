# complete line case for ALL x (no bound): integer distance to Q_j forces (R-X)(R+X)=N_j, finitely many x.
import json
from sympy import factorint, divisors
D=json.load(open(__import__('sys').argv[1] if len(__import__('sys').argv)>1 else 'hepta22270.json'))['distance_matrix']; d=D[0][1]
S={}
for j in range(2,7):
    nj=D[0][j]**2-D[1][j]**2+d*d; N=4*d*d*D[0][j]**2-nj*nj; assert N>0
    xs=set()
    for e in divisors(N):
        f=N//e
        if e>f or (e+f)%2: continue
        R=(e+f)//2
        if R%(2*d): continue
        for X in {(f-e)//2, -(f-e)//2}:
            if (X+nj)%(2*d)==0:
                x=(X+nj)//(2*d)
                if x not in (0,d): xs.add(x)
    S[j]=xs; print(j,N,factorint(N),len(xs))
from collections import Counter
cnt=Counter(x for j in S for x in S[j])
print('max integral on line (any x):',2+max(cnt.values()))
for k in sorted(set(cnt.values())): print(k+2, sorted(x for x in cnt if cnt[x]==k)[:20] if k>=2 else len([x for x in cnt if cnt[x]==k]))
M=10**10
import bisect
def mx(lo,hi):
    v=[cnt[x] for x in cnt if lo<=x<=hi and abs(x)<=M and abs(x-d)<=M]
    return 2+max(v) if v else 2
ch=[(-10000000000,-7499997218),(-7499997217,-4999994434),(-4999994433,-2499991650),(-2499991649,11134),(11135,2500013918),(2500013919,5000016702),(5000016703,7500019486),(7500019487,10000022270)]
print('per chunk max', [mx(*c) for c in ch])
print('max integral for M=96000', mx(d-96000,96000))
