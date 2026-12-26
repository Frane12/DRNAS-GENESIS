"""Read-only accepted native extreme full-Omega sampled proxy; actual R owner unknown."""
import json,math
from pathlib import Path
NU=1e-8;Z0=1348.250064;E0=50.005008
def read(p,n):return json.loads(next(Path(p).rglob(n)).read_text())
def calc(raw,M):
 rr=[];In=Ij=0.
 for x in raw:
  t,E,Z,A,B,P,GA=(x[k] for k in ("t","E","Z","A","B","P","GA"));U=2*E;M=max(M,Z,x.get("M_sampled_lower",0),x.get("M_history_sampled_lower",0));K=U*A/M**2;L=math.log(M/Z0);phi=max(0.,math.log(K));gate=K>1;m=A/Z;c=Z/U;v=B/A-m;delta=m-c;gamma=c/m;n=GA/A-NU*c*(3-gamma);j=v+delta**2/m
  assert abs(n-NU*j-(GA/A-NU*(B/A+c)))<1e-8
  y=dict(t=t,E=E,Z=Z,A=A,B=B,P=P,GA=GA,M_sampled_lower=M,L_sampled=L,K_sampled_upper=K,Phi_sampled=phi,Omega_sampled=gate,actual_C_owner="unknown",n=n,j=j,n_gate=n*gate,j_gate=j*gate,record_gate_excluded_at_sample=K<=1,n_minus_nuj=n-NU*j)
  if rr:
   dt=t-rr[-1]["t"];assert dt>0;In+=dt*(y["n_gate"]+rr[-1]["n_gate"])/2;Ij+=dt*(y["j_gate"]+rr[-1]["j_gate"])/2
  a=rr[0] if rr else y
  y.update(I_n_segment=In,I_j_segment=Ij,L_segment_minus_In=L-a["L_sampled"]-In,identity_rhs_segment=(a["Phi_sampled"]-phi)/2-NU*Ij)
  y["identity_sampled_quadrature_defect"]=y["L_segment_minus_In"]-y["identity_rhs_segment"];rr.append(y)
 return rr
def summary(rr):
 return dict(count=len(rr),first=rr[0],last=rr[-1],prefix_margin_min=min(x["L_segment_minus_In"] for x in rr),prefix_margin_max=max(x["L_segment_minus_In"] for x in rr),max_abs_proxy_defect=max(abs(x["identity_sampled_quadrature_defect"]) for x in rr),active_samples=sum(x["Omega_sampled"] for x in rr),excluded_samples=sum(x["record_gate_excluded_at_sample"] for x in rr))
q=read("Q","extreme_Q_rstar_signed_history.json");ex=read("ex","matched_signed_08695.json")
out={};summ={}
for tag,a in q["dense"].items():
 nr=ex["rows"][tag];assert abs(a[-1]["t"]-nr[0]["t"])<1e-13
 for k in ("E","Z","A","B","P","GA"):assert abs(a[-1][k]-nr[0][k])<1e-8*max(1.,abs(a[-1][k]))
 rr=calc(a+nr[1:],a[0]["M_sampled_lower"]);out[tag]=rr;summ[tag]=summary(rr)
sparse=calc(q["sparse_older_actual"],Z0)
result=dict(scope="Original Z0 verified; actual sampled M lower only, source history 0→.07305 lacks signed dense rows, sparse older quadrature NOT merged into dense, no actual C ownership or I_rem. Full Omega sampled proxy is not uncovered R or continuum proof.",dense=out,summary=summ,sparse_older=sparse,sparse_summary=summary(sparse))
Path("extreme_signed_record_proxy.json").write_text(json.dumps(result,indent=2));print("EXTREME_SIGNED_RECORD_PROXY",json.dumps({k:v for k,v in result.items() if k not in ("dense","sparse_older")}),flush=True)
