import json,sys
from fractions import Fraction as Fr
from math import isqrt
exec(open('check.py').read().split('ncand=0')[0].replace("M=int(sys.argv[3]); ","M=10**12; ").replace("H=json.load(open(sys.argv[1]))","H=json.load(open('hepta66810.json'))"))
import sys; a,b,side=int(sys.argv[1]),int(sys.argv[2]),1
x=Fr(a*a-b*b+d*d,2*d); y2=a*a-x*x
print('x',x,'y2',y2, 'y2/2002', y2/2002)
for j in range(2,n):
  pr=rsqrt(y2*Y2[j]); q=(x-X[j])**2+y2+Y2[j]-2*side*sg[j]*pr if pr is not None else None
  print(j, q, rsqrt(q) if q is not None else None)
import itertools, math
# coordinates as (x, ycoef) with y = ycoef*sqrt(2002)
pts={}
for j in range(n):
  if j==0: pts[j]=(Fr(0),Fr(0)); continue
  if j==1: pts[j]=(Fr(d),Fr(0)); continue
  yc=rsqrt(Y2[j]/2002); pts[j]=(X[j], sg[j]*yc)
pts['P']=(x, side*rsqrt(y2/2002))
S=[0,1,3,4,5,6,'P']
def coll(p,q,r): return (q[0]-p[0])*(r[1]-p[1])-(r[0]-p[0])*(q[1]-p[1])==0
print('collinear triples',[t for t in itertools.combinations(S,3) if coll(*[pts[k] for k in t])])
def conc(p,q,r,s):
  rows=[]
  for (X_,Yc) in (p,q,r,s): rows.append([X_*X_+2002*Yc*Yc, X_, Yc, Fr(1)])
  from fractions import Fraction
  # determinant 4x4
  def det(m):
    if len(m)==1: return m[0][0]
    return sum((-1)**i*m[0][i]*det([r[:i]+r[i+1:] for r in m[1:]]) for i in range(len(m)))
  return det(rows)==0
print('concyclic quadruples',[t for t in itertools.combinations(S,4) if conc(*[pts[k] for k in t])])
print('also original H:',[t for t in itertools.combinations(range(7),4) if conc(*[pts[k] for k in t])])
