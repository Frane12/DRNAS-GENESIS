"""Rational outer LP bounds for normalized positive matrix spectral measures.
Verifier uses only Python standard library. For proof premises see README.
"""
from fractions import Fraction as Q
import json,sys
from pathlib import Path
N=16
D=[[1,0,0],[0,1,0],[0,0,1],[1,1,0],[1,-1,0],[1,0,1],[1,0,-1],[0,1,1],[0,1,-1]]
EDGES=sorted(set([Q(j,40) for j in range(41)]+[Q(181,200)]))
BINS=list(zip(EDGES,EDGES[1:])); DIM=6*len(BINS)
def kernel(q,t):return (q**t+q**(N-t))/(1+q**N)
def direction(d):
 x,y,z=d;return [x*x,y*y,z*z,2*x*y,2*x*z,2*y*z]
A_DIR=list(map(direction,D))
def add(row,j,coeff,fac):
 for k,v in enumerate(coeff):
  if v and fac:row[6*j+k]=v*fac

def system(lo,hi):
 A=[];b=[]
 for j in range(len(BINS)):
  for a in A_DIR:
   row={};add(row,j,a,Q(-1));A.append(row);b.append(Q(0))
 for d,a in enumerate(A_DIR):
  for t in range(9):
   for s in [1,-1]:
    row={}
    for j,(l,h) in enumerate(BINS):add(row,j,a,s*kernel(l if s==1 else h,t))
    A.append(row);b.append(hi[d][t] if s==1 else -lo[d][t])
 return A,b

def objective(which):
 c=[Q(0)]*DIM
 for j,(l,h) in enumerate(BINS):
  # e^-0.1 >= 0.9 and e^-0.1 <= 0.905, by Taylor inequalities.
  v=1 if which=='upper' and h>=Q(9,10) else -1 if which=='lower' and l>=Q(181,200) else 0
  for k in range(3):c[6*j+k]=Q(v)
 return c

def trace_limits(lo,hi):
 return sum(max(Q(0),lo[d][0]) for d in range(3)),sum(hi[d][0] for d in range(3))

def exact_bound(lo,hi,which,y):
 A,b=system(lo,hi);c=objective(which)
 assert len(A)==len(y) and all(v>=0 for v in y)
 r=c[:]
 for row,yi in zip(A,y):
  if yi:
   for k,v in row.items():r[k]-=yi*v
 # |W_ij| <= (W_ii+W_jj)/2 by positivity in e_i +/- e_j.
 delta=Q(0)
 for j in range(len(BINS)):
  x=r[6*j:6*j+6]
  delta=max(delta,x[0]+(abs(x[3])+abs(x[4]))/2,x[1]+(abs(x[3])+abs(x[5]))/2,x[2]+(abs(x[4])+abs(x[5]))/2)
 tl,th=trace_limits(lo,hi);assert 0<tl<=th
 bound=sum(v*w for v,w in zip(y,b))+delta*th
 fraction=min(Q(1),bound/tl) if which=='upper' else max(Q(0),-bound/th)
 # Negative upper bound would prove infeasibility, not a physical bound.
 assert which!='upper' or bound>=0
 return bound,fraction,delta

def verify(path='certificates84.json'):
 o=json.loads(Path(path).read_text())
 for name,r in o.items():
  lo=[[Q(v) for v in row] for row in r['lo']];hi=[[Q(v) for v in row] for row in r['hi']]
  assert all(a<=b for l,h in zip(lo,hi) for a,b in zip(l,h))
  if name=='YM83_validation_nominal_2SE':
   assert hi[3][8]<0
   print(name,'EXACT_CONTRADICTION_TO_POSITIVE_MODEL',str(hi[3][8]))
  for which,w in r['certificates'].items():
   y=list(map(Q,w['y']));bound,f,delta=exact_bound(lo,hi,which,y)
   assert str(bound)==w['bound_exact'] and str(f)==w['fraction_exact'] and str(delta)==w['repair_exact']
   print(name,which,'VERIFIED_EXACT',float(f),'repair',float(delta))
if __name__=='__main__':verify(sys.argv[1] if len(sys.argv)>1 else 'certificates84.json')
