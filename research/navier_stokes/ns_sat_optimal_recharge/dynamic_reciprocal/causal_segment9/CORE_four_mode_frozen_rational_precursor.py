#!/usr/bin/env python3
"""Frozen exact rational CORE four-mode periodic precursor. No finite R3 localization identified with this field."""
import json,sys
from fractions import Fraction as F
from CORE_adverse_pressure_actual_3D_stress import canonical
a=F(133,125);seed=[((1,-1,0),(2*a,2*a,4*a)),((1,-1,1),(-1,3,4)),((1,0,0),(0,-1,-2)),((0,1,0),(1,0,2))]
rows=[];exact=[]
for k,v in seed:
 assert sum(i*j for i,j in zip(k,v))==0
 for sign in (-1,1):
  kk=[sign*x for x in k];vv=[[float(x),0.] for x in v];rows.append([kk,vv]);exact.append([kk,[str(x) for x in v]])
rows.sort(key=lambda x:x[0]);exact.sort(key=lambda x:x[0]);U=72+48*a*a;Z=176+96*a*a;A=488+192*a*a
Pp=248-F(9856,45)*a*a;Cr=-F(2464,9)+F(354304,135)*a*a
assert Pp>0 and Cr>0 and a*a<F(1395,1232)
r=dict(scope='True four-mode periodic precursor from exact rational coefficients; normalized torus average but raw U unchanged. No R3 transfer claim. epsilon fixed 1/16 numerical diagnostic, no claim of existential asymptotic separation at this value.',alpha=str(a),alpha_sq=str(a*a),exact_modes=exact,modes=rows,field_sha=canonical(rows),U_exact=str(U),Z_exact=str(Z),A_exact=str(A),Pprime_Euler_exact=str(Pp),regenerated_self_coefficient_num_exact=str(Cr),P0_pressure_exact=str((-176-F(50176,45)*a*a)/Z),epsilon=1/16)
json.dump(r,open(sys.argv[1],'w'),sort_keys=True);print('CORE_FOUR_MODE_FROZEN',json.dumps(r),flush=True)
