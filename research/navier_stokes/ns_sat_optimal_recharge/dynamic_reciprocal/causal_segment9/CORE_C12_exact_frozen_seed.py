#!/usr/bin/env python3
"""Frozen exact trig C12 seed from CORE 6b3246e286..., no retune."""
import math,json,sys
from fractions import Fraction as F
import numpy as np
from CORE_adverse_pressure_actual_3D_stress import canonical,diag,simple,embed,mesh
nu=F(1,5000);eta=delta=F(1,100);zeta=F(1,10000);sigma=12*nu
Uraw=1+(zeta*zeta+delta*delta)/2+eta*eta/4+sigma*sigma*(1+eta*eta)/4
norm=math.sqrt(float(Uraw));m={}
def sincos(comp,amp,terms):
 # Each term is (axis, frequency, sine?). One sine in each monomial.
 from itertools import product
 for signs in product((-1,1),repeat=len(terms)):
  k=[0,0,0];v=amp
  for (axis,w,sine),sgn in zip(terms,signs):
   k[axis]+=sgn*w
   v*=F(-sgn,2) if sine else F(1,2) # imaginary factor, exp(ikx)
  r=m.setdefault(tuple(k),[F(0)]*3);r[comp]+=v
sincos(0,F(1),[(1,1,True)])
sincos(0,zeta,[(2,1,True)])
sincos(1,delta,[(0,1,True)])
sincos(2,F(1),[(0,1,True)])
sincos(2,-eta,[(0,2,True),(1,1,False)])
sincos(2,-sigma,[(1,1,True),(0,1,False)])
sincos(2,eta*sigma,[(1,2,True),(0,2,False)])
assert all(sum(k[j]*v[j] for j in range(3))==0 for k,v in m.items())
assert sum(sum(x*x for x in v) for v in m.values())==Uraw
rows=[[list(k),[[0.,float(x)/norm] for x in m[k]]] for k in sorted(m) if any(m[k])]
sha=canonical(rows);uh=embed(rows,48);ks,q=mesh(48);a=simple(uh,ks,q);a['nu']=float(nu);d=diag(uh,48,15,0.,float(nu))
# Compare numerical same initial field against independent original CORE N96.
r=json.load(open(sys.argv[1]));ref=next(q for q in r['rows'] if q['N']==96 and q['C']==12);assert ref['pass_candidate']
vals={'U':a['U'],'Z':a['Z'],'A':a['A'],'P':a['P'],'Cp':d['Cp'],'K':d['K'],'B':d['B'],'chi':d['chi'],'X':d['X'],'z':d['z'],'Splus':d['Splus'],'I_b_s':d['Ibs'],'net':d['net_shifted']}
errors={k:abs(v-ref[k])/max(abs(v),abs(ref[k]),1e-12) for k,v in vals.items()}
assert max(errors.values())<1e-6,(errors,vals,ref)
out=dict(scope='Exact rational unnormalized trig mode coefficients and Uraw, common sqrt normalization represented in float. Algebraically identical frozen C12, independent N96 preflight matched rather than outcome-based re-tuning.',field_sha=sha,modes=rows,chosen=a,epsilon=1/16,original_core='6b3246e286b6bcf6970777ea15e054532df00b40',Uraw=str(Uraw),exact_modes=[(k,[str(x) for x in m[k]]) for k in sorted(m)],preflight_errors=errors,original=ref,actual=vals)
json.dump(out,open(sys.argv[2],'w'),sort_keys=True)
print('CORE_C12_FROZEN',json.dumps({k:v for k,v in out.items() if k not in ('modes','exact_modes')}),flush=True)
