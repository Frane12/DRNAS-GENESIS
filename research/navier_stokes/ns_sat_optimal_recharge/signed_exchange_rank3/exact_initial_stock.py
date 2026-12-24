
"""Exact Euler integrated unmasked stocks and their derivatives, rank3 initial field."""
from fractions import Fraction as Q
import json
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from optimal_recharge import *
KS=[[1,0,0],[0,1,0],[1,1,0],[0,0,1],[1,0,1],[1,1,1]]; X=[0,-1000,-3000,-1000,1000,-2000,-1000,-2000,2000,-2000,-4000,-4000,-2000,-1000,-3000,2000,1000,-2000,-1000,-4000,3000,1000,1000,3000]
u=field(KS,X); o={k:(neg(cross(k,v[1])),cross(k,v[0])) for k,v in u.items()}
def cvconv(a,b):
 out={}
 for p,v in a.items():
  for q,w in b.items():
   k=add(p,q);out[k]=cvadd(out.get(k,ZERO),cvcross(v,w))
 return out
def dconv(a,b):
 out={}
 for p,v in a.items():
  for q,w in b.items():
   k=add(p,q);z=(dot(v[0],w[0])-dot(v[1],w[1]),dot(v[0],w[1])+dot(v[1],w[0]));old=out.get(k,(0,0));out[k]=(old[0]+z[0],old[1]+z[1])
 return out
def vadd(a,b):return {k:cvadd(a.get(k,ZERO),b.get(k,ZERO)) for k in set(a)|set(b)}
def dadd(a,b):
 return {k:tuple(x+y for x,y in zip(a.get(k,(0,0)),b.get(k,(0,0)))) for k in set(a)|set(b)}
def ip(a,b):return sum(cvdot(v,b.get(k,ZERO)) for k,v in a.items())
def dip(a,b):return sum(dot(v,b.get(k,(0,0))) for k,v in a.items())
L=cvconv(u,o);g=dconv(u,o);w={k:project(k,v) for k,v in L.items()};ot={k:(neg(cross(k,v[1])),cross(k,v[0])) for k,v in w.items()}
Lt=vadd(cvconv(w,o),cvconv(u,ot));gt=dadd(dconv(w,o),dconv(u,ot))
U=ip(u,u);Z=ip(o,o);H=sum(norm(k)*cvdot(v,w[k]) for k,v in u.items());assert (U,Z,H)==(442,966,134)
L2=ip(L,L);g2=dip(g,g);Qchi=2*ip(L,Lt);Qg=2*dip(g,gt);Qeta=Qchi+Qg;rho1=2*H/Z
SB=L2/Z**2;SP=g2/Z**2;SC=SB+SP
out=dict(U=U,Z=Z,H=H,chi_integral=L2,g2_integral=g2,eta_integral=L2+g2,Qchi=Qchi,Qg=Qg,Qeta=Qeta,SB=SB,Sparallel=SP,SC=SC,SBprime=Qchi/Z**2-2*rho1*SB,Sparallelprime=Qg/Z**2-2*rho1*SP,SCprime=Qeta/Z**2-2*rho1*SC)
print(json.dumps(out,default=str,separators=(',',':')))
