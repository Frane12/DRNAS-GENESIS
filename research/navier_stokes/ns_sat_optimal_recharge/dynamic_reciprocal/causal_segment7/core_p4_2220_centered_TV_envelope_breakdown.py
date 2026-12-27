#!/usr/bin/env python3
"""Exact term decomposition of certified conservative WA/Z total variation envelope.
Not measured physical transfers; uses same exact six prefix m,I4 bounds."""
import json,sys,math
from fractions import Fraction as F
sys.set_int_max_str_digits(0)
nu=F(1,1000);z=F(8);den=10**14
def up(x,d=den):
 assert x>=0
 q=-(-x.numerator*d*d//x.denominator);r=math.isqrt(q)
 return F(r+(r*r<q),d)
def ceil(x,d=den):return F(-(-x.numerator*d//x.denominator),d)
def enc(x):
 if isinstance(x,F):return str(x)
 if isinstance(x,dict):return {k:enc(v) for k,v in x.items()}
 if isinstance(x,list):return [enc(v) for v in x]
 return x
def preview(x):return format(float(x),".8g")
data=json.load(open(sys.argv[1]));assert data["state_payload"]=="939b88c1dd609ac2d211e7f03d2dd44394c351af6dab6c78b012f38615d43ca4"
assert len(data["rows"])==2220 and len(data["checkpoints"])==6 and F(data["Z_lower"])==z
out=[]
for chk in data["checkpoints"]:
 m,I,T=map(F,[chk["m3_sup"],chk["I4_upper"],chk["time"]])
 om=nu*m+16*m*m;At=3*om;A1=9*m;A2=3*m+144*m*m
 rho=64*m*m/z;R1=48*m*m/z;R2=34*m*m/z
 Rw=16*m*om/z;Rz=16*m**3*om/z**2
 W0=rho;W1=R1;W2=R2+R1**2;Wt=(rho+2)*(Rw+Rz)
 zp=2*m*om
 d0=W0/z
 d1={"orientation_gradient":W0*A1/z,"density_gradient":2*W1/z}
 d2={"orientation_Hessian":W0*A2/z,"mixed_density_orientation_gradients":2*W1*A1/z,
     "density_Hessian":2*R2/z,"density_gradient_square":2*R1**2/z}
 dt={"orientation_time_derivative":W0*At/z,
     "local_log_density_direct_omega_t":2*Rw/z,
     "local_log_density_internal_Z_normalization":2*Rz/z,
     "centering_Bprime_direct_omega_t":2*(rho+1)*Rw/z,
     "centering_Bprime_internal_Z_normalization":2*(rho+1)*Rz/z,
     "external_Z_normalization":2*W0*zp/z**2}
 D1,D2,Dt=map(lambda d:sum(d.values(),F(0)),[d1,d2,dt])
 assert [d0,D1,D2,Dt]==list(map(F,chk["TV"]["coefficient_bounds"]["WA_over_Z"]))
 amp=134*m*m*up(T*I)
 terms={}
 terms["nonlinear_forcing_comparable"]=amp*5*d0
 for k,v in d2.items():terms["nonlinear_forcing_Schur_"+k]=amp*288*v
 visc=2*nu*I
 terms["viscosity_comparable"]=visc*5*d0
 for k,v in d1.items():terms["coefficient_gradient_comparable_"+k]=visc*30*v
 for k,v in d2.items():
  terms["viscosity_far_Schur_"+k]=visc*288*v
  terms["coefficient_gradient_far_Schur_"+k]=visc*288*v
 for k,v in dt.items():terms["coefficient_time_"+k]=126*I*v
 subtotal=sum(terms.values(),F(0));total=F(chk["TV"]["WA_over_Z"])
 assert ceil(subtotal)==total
 groups={
  "nonlinear_forcing":sum(v for k,v in terms.items() if k.startswith("nonlinear_")),
  "viscosity_and_coefficient_gradient":sum(v for k,v in terms.items() if k.startswith(("viscosity_","coefficient_gradient_"))),
  "orientation_time":terms["coefficient_time_orientation_time_derivative"],
  "local_log_density_direct":terms["coefficient_time_local_log_density_direct_omega_t"],
  "local_log_density_Z":terms["coefficient_time_local_log_density_internal_Z_normalization"],
  "centering_direct":terms["coefficient_time_centering_Bprime_direct_omega_t"],
  "centering_internal_Z":terms["coefficient_time_centering_Bprime_internal_Z_normalization"],
  "external_Z_normalization":terms["coefficient_time_external_Z_normalization"]}
 assert sum(groups.values(),F(0))==subtotal
 row=dict(time=T,rows=chk["rows"],m3=m,I4=I,total=total,subtotal=subtotal,
  groups=groups,terms=terms,percent={k:100*v/total for k,v in groups.items()},
  dominant=sorted(terms,key=terms.get,reverse=True)[:5])
 out.append(row)
 print("CORE_CENTERED_TV_BREAKDOWN",chk["rows"],preview(total),str({k:preview(v) for k,v in groups.items()}),flush=True)
 print("CORE_CENTERED_TV_DOMINANT",chk["rows"],str([(k,preview(terms[k]),preview(100*terms[k]/total)) for k in row["dominant"]]),flush=True)
assert [r["rows"] for r in out]==[100,500,1000,1500,2000,2220]
print("CORE_CENTERED_TV_BREAKDOWN_PASS",len(out),flush=True)
json.dump(enc(dict(scope="exact algebra decomposition of upper envelope only; not measured signed contractions or future regularity",
 state_payload=data["state_payload"],chain_terminal=data["chain_terminal"],rows=out)),open(sys.argv[2],"w"),sort_keys=True)
