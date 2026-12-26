
"""Exact pressure/strain split of Euler H'=P' at rank3 initial field."""
from fractions import Fraction as Q
import json
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from optimal_recharge import *
KS=[[1,0,0],[0,1,0],[1,1,0],[0,0,1],[1,0,1],[1,1,1]]
X=[0,-1000,-3000,-1000,1000,-2000,-1000,-2000,2000,-2000,-4000,-4000,-2000,-1000,-3000,2000,1000,-2000,-1000,-4000,3000,1000,1000,3000]
u=field(KS,X)
o={k:(neg(cross(k,v[1])),cross(k,v[0])) for k,v in u.items()}
def ca(a,b):return (a[0]+b[0],a[1]+b[1])
def cm(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def cs(s,a):return (s*a[0],s*a[1])
def cd(k,v):return (dot(k,v[0]),dot(k,v[1]))
def cvcd(v,w):return (dot(v[0],w[0])-dot(v[1],w[1]),dot(v[0],w[1])+dot(v[1],w[0]))
def cmv(a,v):return (sub(scale(a[0],v[0]),scale(a[1],v[1])),add(scale(a[0],v[1]),scale(a[1],v[0])))
def scalarvec(a,k):return (scale(a[0],k),scale(a[1],k))
S={};src={}
for p,v in u.items():
 for q,w in o.items():
  k=add(p,q)
  # S_p * ω_q = i/2 [u_p (p·ω_q)+p (u_p·ω_q)]
  value=cvadd(cmv(cd(p,w),v),scalarvec(cvcd(v,w),p))
  value=cmv((Q(0),Q(1,2)),value)
  S[k]=cvadd(S.get(k,ZERO),value)
 for q,w in u.items():
  k=add(p,q);value=cs(-1,cm(cd(p,w),cd(q,v)))
  src[k]=ca(src.get(k,(0,0)),value)
p_hat={k:cs(Q(1,norm(k)),v) for k,v in src.items() if norm(k)}
strain=sum(cvnorm(v) for v in S.values())
pressure=(Q(0),Q(0))
for p,v in o.items():
 for q,w in o.items():
  k=add(p,q);pressure=ca(pressure,cm(cm(cd(k,v),cd(k,w)),p_hat.get(neg(k),(0,0))))
assert pressure[1]==0
assert strain==76692 and pressure[0]==17624
assert strain+pressure[0]==94316
print(json.dumps(dict(strain=str(strain),pressure=str(pressure[0]),Hprime=str(strain+pressure[0]),verdict='PASS'),separators=(',',':')))
