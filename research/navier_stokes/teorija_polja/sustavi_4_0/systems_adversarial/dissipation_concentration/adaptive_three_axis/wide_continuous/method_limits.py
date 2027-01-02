"""Exact rational two-sided exponential and Riccati bootstrap method boundary.
The method-limit result concerns only the declared sufficient bound, never true singularity.
"""
from fractions import Fraction as F
import json,sys,math
from pathlib import Path
def exp_interval(z,bits=60):
 assert z>=0
 term=F(1);lo=term;n=0
 while n<4096:
  n+=1;term*=z/n;lo+=term
  if z<F(n+2):
   next_term=term*z/(n+1);tail=next_term/(1-z/(n+2))
   if tail<=lo/F(1<<bits):return lo,lo+tail,n
 return None
def check(d,tol=F(1,10)):
 H=d["H3"];h=F(d["T"]);a=F(H["A3_upper"]);C=F(H["initial_H3_bound"])+F(H["R3_upper"]);b=F(70)
 # Optimal constant-radius exponential bootstrap.
 op=exp_interval(a*h+1)
 # Bihari/Riccati comparison: y <= exp(ah) C/(1 - (b C/a)(exp(ah)-1)).
 ab=exp_interval(a*h)
 if not op or not ab:return dict(status="UNKNOWN_EXP_RESOURCE")
 o0,o1,no=op
 optl=b*h*C*o0;optu=b*h*C*o1
 optstatus="CERT_PASS_CONTINUATION" if optu<1 else "METHOD_LIMIT" if optl>=1 else "UNKNOWN_ROUNDING"
 e0,e1,ne=ab
 factor=b*C/a if a else F(0)
 dlow=1-factor*(e1-1) if a else 1-b*C*h
 dhigh=1-factor*(e0-1) if a else dlow
 if dlow>0:
  upper=e1*C/dlow if a else C/dlow
  status="CERT_PASS_CONTINUATION"; tolstatus="CERT_ERROR_BELOW_TOL" if upper<tol else "TOL_NOT_CERTIFIED"
 elif dhigh<=0:
  upper=None;status="METHOD_LIMIT";tolstatus="TOL_NOT_CERTIFIED"
 else:
  upper=None;status="UNKNOWN_ROUNDING";tolstatus="TOL_NOT_CERTIFIED"
 def rec(x):return None if x is None else str(x)
 return dict(T=str(h),C=str(C),a=str(a),rho_optimal=str(1/(b*h)),constant_radius_status=optstatus,constant_radius_margin_lower=float(1-optu),constant_radius_margin_upper=float(1-optl),riccati_status=status,riccati_denominator_lower=float(dlow),riccati_denominator_upper=float(dhigh),riccati_H3_bound_exact=rec(upper),riccati_H3_bound_display=None if upper is None else float(upper),tol=str(tol),tolerance_status=tolstatus,terms=ne)
if __name__=='__main__':
 results=[check(json.load(open(f))) for f in sys.argv[1:]]
 json.dump(results,open('method_limits.json','w'),indent=2); print(json.dumps([{k:v for k,v in x.items() if k not in ['riccati_H3_bound_exact']} for x in results],indent=2))
