# independent numerical check: build H by trilateration in high precision, place P both sides, count integral distances
import json,sys,gzip
from mpmath import mp, mpf, sqrt, nint
mp.dps=90
D=json.load(open('../pkg/hepta22270.json'))['distance_matrix']; d=D[0][1]
Q=[(mpf(0),mpf(0)),(mpf(d),mpf(0))]
x2=(mpf(D[0][2])**2-D[1][2]**2+d*d)/(2*d); Q.append((x2,sqrt(D[0][2]**2-x2**2)))
for j in range(3,7):
    xj=(mpf(D[0][j])**2-D[1][j]**2+d*d)/(2*d); yj=sqrt(D[0][j]**2-xj**2)
    # choose sign using distance to vertex 2
    e1=abs(sqrt((xj-Q[2][0])**2+(yj-Q[2][1])**2)-D[2][j]); e2=abs(sqrt((xj-Q[2][0])**2+(yj+Q[2][1])**2)-D[2][j])
    Q.append((xj, yj if e1<e2 else -yj))
for i in range(7):
    for j in range(7):
        assert abs(sqrt((Q[i][0]-Q[j][0])**2+(Q[i][1]-Q[j][1])**2)-D[i][j])<mpf(10)**-60
M=int(sys.argv[2]); f=gzip.open(sys.argv[1],'rt') if sys.argv[1].endswith('gz') else open(sys.argv[1])
hist={}; best=[]; npts=0
for line in f:
    a,b=map(int,line.split())
    if a>M or b>M: continue
    x=(mpf(a)**2-b*b+d*d)/(2*d); y2=a*a-x*x
    if y2<=mpf(10)**-40: continue
    y=sqrt(y2)
    for s in (1,-1):
        npts+=1; k=2; isv=False
        for j in range(2,7):
            r=sqrt((x-Q[j][0])**2+(s*y-Q[j][1])**2)
            if r<mpf(10)**-30: isv=True; continue
            if abs(r-nint(r))<mpf(10)**-45 and 1<=nint(r)<=M: k+=1
        key=(k,isv); hist[key]=hist.get(key,0)+1
        if k>=6 and not isv: best.append((a,b,s,k))
print('points',npts,'hist (k,isVertex):',sorted(hist.items())); print('k>=6 non-vertex:',best)
