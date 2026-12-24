
"""Exact continuum viscosity certificate for a fixed rational Fourier field."""
from fractions import Fraction as Q
import json
from quadratic_jet import jet
KS=[[1,1,0],[2,0,1],[3,1,1]]
X=[-1000,-1000,-1000,-4000,-1000,0,-1000,-1000,-4000,-1000,2000,0]
RAW=[[[1,1,0],[1,-1,1],[4,-4,1]],[[2,0,1],[0,-1,0],[1,-1,-2]],[[3,1,1],[2,-7,1],[0,2,-2]]]
def mul(a,b):
 z=[Q(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):z[i+j]+=x*y
 return z
def interpolate(values):
 # Newton forward differences at integers 0,...,degree.
 out=[Q(0)]*len(values);basis=[Q(1)];d=list(values)
 for j in range(len(values)):
  for k,v in enumerate(basis):out[k]+=d[0]*v
  d=[b-a for a,b in zip(d,d[1:])]
  basis=[x/Q(j+1) for x in mul(basis,[Q(-j),Q(1)])]
 return out
def eval(a,v):
 return sum(x*v**j for j,x in enumerate(a))
def interval():
 # Derivative degrees follow exactly w=b−νa (1), w_t=b_t−νa_t (2),
 # b_t (1), b_tt (2), H (1), H' (2), H'' (3).
 # Thus V=νQ, V'=νQ', V''=νQ'' have degrees 1,2,3 in ν.
 rows=[jet(KS,X,Q(i)) for i in range(5)]
 anchor=jet(KS,X,Q(83,260700));assert anchor['strict']
 cert={};end=Q(1,50)
 for name,degree in [('H',1),('V',1),('Vprime',2),('Vsecond',3)]:
  coeff=interpolate([r[name] for r in rows[:degree+1]])
  assert all(eval(coeff,r['nu'])==r[name] for r in rows+[anchor])
  lower=coeff[0]+sum(min(Q(0),x)*end**i for i,x in enumerate(coeff[1:],1))
  assert lower>0
  cert[name]={'coeff':coeff,'lower_0_to_1_50':lower}
 return dict(ks=KS,x=X,raw_positive_modes=RAW,viscosity_interval='0<nu<=1/50',polynomials=cert,anchor=anchor)
if __name__=='__main__':print(json.dumps(interval(),default=str,separators=(',',':')))
