#!/usr/bin/env python3
"""Raw R physical-source and critical-log ledger, read-only accepted local samples.
Keep exact algebraic cancellations and unknown historical prefix separate.
"""
import math,json
from pathlib import Path
src=json.loads(next(Path("parent").rglob("extreme_weighted_log_record_local_08925.json")).read_text())
NU=src["nu"];Z0=src["initial_Z0"]
assert NU==1e-8 and Z0==1348.250064
def close(a,b,tol=2e-8):
 assert abs(a-b)<=tol*max(1.,abs(a),abs(b)),(a,b)
def calc(x):
 U,Z,A,B,P,GA,c,m,j,n,X,WJ=(x[k] for k in ("U","Z","A","B","P","GA","c","m","j","n","X","WJ"))
 # No ad hoc removal of a positive or negative component. j counted in its own
 # already-paid term only. Viscous R components here are algebraic, not new spend.
 a=2*GA/A;p=-(10/3)*P/Z;v=NU*((10/3)*m-6*c+2*c*c/m)
 R=Z*WJ
 close(R,a+p+v);close(R,2*n-(5/3)*x["Zp"]/Z)
 gram=U*A-Z*Z;assert gram>0
 ell=(U*B-Z*A)/gram;Jorth=GA-ell*P
 o=2*Jorth/A;align=2*(ell/A-5/(3*Z))*P
 close(R,o+align+v)
 ratio=U*A/(Z**(5/3)*Z0**(1/3));psi=max(math.log(ratio),0.);chi=int(psi>0.);J=math.log1p(psi)
 close(math.log(ratio),math.log(x["K_sampled_upper"])+2*math.log(x["M_history_sampled_lower"]/Z)+math.log(Z/Z0)/3)
 psip=chi*(R-2*NU*j);Jp=psip/(1+psi)
 w=chi/(1+psi);wrec=1/(1+math.log(X))
 return dict(t=x["t"],R=R,R_GA=a,R_P=p,R_visc_algebraic=v,R_orthogonal=o,R_alignment=align,record_X=X,psi=psi,J=J,psi_prime_proxy=psip,J_prime_proxy=Jp,active=chi,raw_paid=2*NU*j,
  critical_source=w*R,critical_cost=w*2*NU*j,critical_GA=w*a,critical_P=w*p,critical_visc_algebraic=w*v,critical_orthogonal=w*o,critical_alignment=w*align,
  critical_Rpos=w*max(R,0.),critical_Rneg=w*min(R,0.),record_weight_source=wrec*R,record_weight_paid=wrec*2*NU*j,
  record_weight_GA=wrec*a,record_weight_P=wrec*p,record_weight_visc_algebraic=wrec*v)
def integ(rows):
 rr=[calc(x) for x in rows]
 assert all(r["active"] for r in rr),"activation crossing requires separate slice"
 keys=("R","R_GA","R_P","R_visc_algebraic","R_orthogonal","R_alignment","raw_paid","critical_source","critical_cost","critical_GA","critical_P","critical_visc_algebraic","critical_orthogonal","critical_alignment","critical_Rpos","critical_Rneg","record_weight_source","record_weight_paid","record_weight_GA","record_weight_P","record_weight_visc_algebraic")
 I={k:0. for k in keys};sec=[];a0=rr[0];a0["cumulative_from_local_anchor"]=dict(I)
 for a,b in zip(rr,rr[1:]):
  h=b["t"]-a["t"];assert h>0
  for k in keys:I[k]+=h*(a[k]+b[k])/2
  deltaJ=b["J"]-a0["J"]
  sec.append(dict(t0=a["t"],t1=b["t"],R_secant=(b["R"]-a["R"])/h,R_GA_secant=(b["R_GA"]-a["R_GA"])/h,R_P_secant=(b["R_P"]-a["R_P"])/h))
  b["cumulative_from_local_anchor"]=dict(I,delta_J=deltaJ,critical_Jprime_quadrature_defect=I["critical_source"]-I["critical_cost"]-deltaJ,
   J_minus_local_signed_source=b["J"]-I["critical_source"],Jminus_expected_from_local_anchor=a0["J"]-I["critical_cost"],
   critical_GA_cancelled_by_P_and_visc=I["critical_GA"]-I["critical_source"],critical_signed_component_defect=I["critical_source"]-(I["critical_GA"]+I["critical_P"]+I["critical_visc_algebraic"]),
   critical_ortho_alignment_defect=I["critical_source"]-(I["critical_orthogonal"]+I["critical_alignment"]+I["critical_visc_algebraic"]),
   record_weight_signed_component_defect=I["record_weight_source"]-(I["record_weight_GA"]+I["record_weight_P"]+I["record_weight_visc_algebraic"]))
 return dict(first=rr[0],last=rr[-1],steps=len(sec),all_active_sampled=True,integrals=rr[-1]["cumulative_from_local_anchor"],secant_R_range=[min(r["R_secant"] for r in sec),max(r["R_secant"] for r in sec)],all_R_secants_negative=all(r["R_secant"]<0 for r in sec),all_R_samples_positive=all(r["R"]>0 for r in rr),rows=rr,secants=sec)
out=dict(scope="Exact AC clipped log chain identity on smooth positive U/Z/A, evaluated only via native accepted sampled trapezoid on .08895-.08925 own histories. Earlier actual source/paid prefix unobserved, no reset. J minus critical source equals J0 minus already-paid j; not an independent deficit. Separate alternative record weight 1/(1+logX) diagnostic, not equivalent to Ψ gate, no new spend. Raw R native sample values and signed component sums; secants not native endpoint derivatives.",nu=NU,initial_Z0=Z0,prefix=src["prefix"],lineage=src["lineage"],outputs={tag:integ(r["rows"]) for tag,r in src["outputs"].items()})
Path("extreme_raw_critical_log_local_08925.json").write_text(json.dumps(out,indent=2,allow_nan=False))
print("RAW_CRITICAL_LOCAL_RECORD_SUMMARY",json.dumps(dict(out,outputs={k:{a:b for a,b in v.items() if a not in ("rows","secants")} for k,v in out["outputs"].items()}),allow_nan=False),flush=True)
