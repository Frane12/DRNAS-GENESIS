#!/usr/bin/env python3
"""Same verified 2220 prefix: sharper coefficient bounds, exact centering covariance."""
import sys,json,math
from fractions import Fraction as F
sys.set_int_max_str_digits(0)
nu=F(1,1000);z=F(8);den=10**14
def up(x,d=den):
 q=-(-x.numerator*d*d//x.denominator);r=math.isqrt(q);return F(r+(r*r<q),d)
def ceil(x,d=den):return F(-(-x.numerator*d//x.denominator),d)
def enc(x):
 if isinstance(x,F):return str(x)
 if isinstance(x,dict):return {k:enc(v) for k,v in x.items()}
 if isinstance(x,list):return [enc(v) for v in x]
 return x
data=json.load(open(sys.argv[1]));assert data['state_payload']=='939b88c1dd609ac2d211e7f03d2dd44394c351af6dab6c78b012f38615d43ca4'
assert len(data['rows'])==2220 and len(data['checkpoints'])==6 and F(data['Z_lower'])==z
out=[]; invsqrt=up(1/z)
for chk in data['checkpoints']:
 m,I,T=map(F,[chk['m3_sup'],chk['I4_upper'],chk['time']])
 om=nu*m+16*m*m;At=3*om;A1=9*m;A2=3*m+144*m*m
 rho=64*m*m/z
 # log(1+rho)<=n log2<n, exact rational integer search.
 ell=0
 while F(2**ell)<1+rho:ell+=1
 ell=F(ell)
 b1=3*m*invsqrt; b2=18*m*m/z+m*invsqrt
 d0=ell/z;d1=(ell*A1+2*b1)/z
 d2=(ell*A2+2*b1*A1+2*b2)/z
 cp=5*d0+288*d2;cm=30*d1+288*d2
 # Exact B' covariance; standalone spatially constant coefficient term.
 bprime=om*(ell+1)*invsqrt
 # No B' term here: b_t direct and internal normalization, W A_t and external normalization.
 dt_orientation=ell*At/z
 dt_local_direct=2*om*invsqrt/z
 dt_local_Z=4*om*invsqrt/z
 dt_external_Z=4*ell*om*invsqrt/z
 ca=5+288*A2
 components={
 'nonlinear_forcing':134*cp*m*m*up(T*I),
 'viscosity_and_coefficient_gradient':2*nu*(cp+cm)*I,
 'orientation_time':126*dt_orientation*I,
 'local_log_density_direct':126*dt_local_direct*I,
 'local_log_density_Z':126*dt_local_Z*I,
 'external_Z_normalization':126*dt_external_Z*I,
 'centering_covariance_scalar_static':T*bprime*ca*m*m/z}
 total=ceil(sum(components.values(),F(0)))
 old=F(chk['TV']['WA_over_Z'])
 assert total<old
 item={'time':T,'m3_sup':m,'I4_upper':I,'ell_upper':ell,'coefficient_bounds':{'d0':d0,'d1':d1,'d2':d2,'Bprime':bprime},'components':components,'total_upper':total,'prior_upper':old,'reduction':old/total}
 out.append(item)
 print('CORE_COVARIANCE_SHARPER',str(T),float(total),float(old/total),{k:float(v) for k,v in components.items()})
json.dump(enc({'source_payload':data['state_payload'],'scope':'same actual compact periodic prefix, conservative TV upper not measured; no new dissipation','checkpoints':out}),open(sys.argv[2],'w'),indent=2)
print('CORE_COVARIANCE_SHARPER_PASS',len(out))
