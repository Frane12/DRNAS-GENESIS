"""Actual matched triple-root CENTER read-only post-audit incl Q/threshold, pressure and signed channels."""
import json,math,hashlib
from pathlib import Path
from fractions import Fraction
import numpy as np
tags=("N32-primary","N32-half","N48-spatial")
def rel(a,b):return abs(a-b)/max(1e-14,abs(a),abs(b))
def trap(rr,k):return sum((b["t"]-a["t"])*(a[k]+b[k])/2 for a,b in zip(rr,rr[1:]))
def qdiag(x,nu,M):
 Z,A,B,P,GA=x["Z"],x["A"],x["B"],x["P"],x["GA"];U=x["U"];m=A/Z;b=B/A;p=P/Z;G=U*A-Z*Z;F=U*B-Z*A;ell=F/G
 Q=A/Z**(5/3);lq=x["D"]+4*x["Zprime"]/(3*Z);r=rs=diff=None
 if P>0 and ell>0:
  r=1-GA/(ell*P);rs=1-m/ell*(5/3+nu*(b-5*m/3)/p);diff=r-rs
  assert abs(lq-2*ell/m*p*(rs-r))<1e-9
 return dict(Q=Q,log_Qprime=lq,Qdot=Q*lq,rstar=rs,r_minus_rstar=diff,Fpair_over_P=F/P if P else None,M_sampled_lower=M,record_mask_sampled=rel(M,Z)<1e-12,actual_record_membership="unknown",K_sampled_upper=U*A/M**2)
def sign(rr,k):return {s:sum((x[k]>0 if s=="positive" else x[k]<0 if s=="negative" else x[k]==0) for x in rr if x.get(k) is not None) for s in ("positive","negative","zero")}
def compare(a,b):
 n=a.shape[-1];m=b.shape[-1]
 if n==m:
  ka=np.fft.fftfreq(n,1/n).astype(int);q=sum(x*x for x in np.meshgrid(ka,ka,ka,indexing="ij",sparse=True));return float(np.sqrt(np.sum(abs(a-b)**2*q**2)/np.sum(abs(a)**2*q**2)))
 ka=np.fft.fftfreq(n,1/n).astype(int);kb=np.fft.fftfreq(m,1/m).astype(int);qb=sum(x*x for x in np.meshgrid(kb,kb,kb,indexing="ij",sparse=True))
 pad=np.zeros_like(b);ix=ka%m;pad[:,ix[:,None,None],ix[None,:,None],ix[None,None,:]]=a
 return float(np.sqrt(np.sum(abs(pad-b)**2*qb**2)/np.sum(abs(pad)**2*qb**2)))
data={};summary={};fields={};frozen=None
for tag in tags:
 root=Path("parents")/tag;d=json.loads(next(root.rglob("triple_center_history.json")).read_text());rr=d["rows"];pp=d["pressure"];nu=float(Fraction(d["freeze"]["nu"]))
 if frozen is None:frozen=d["freeze"]
 else:assert frozen==d["freeze"]
 assert d["reason"]=="target" and d["t"]==1 and len(rr)==d["accepted_steps"]+1
 assert all(abs(x["t"]-i*d["dt"])<1e-13 for i,x in enumerate(rr))
 M=0.
 for x in rr:
  M=max(M,x["Z"]);x.update(qdiag(x,nu,M))
  x["Q_positive"]=max(0.,x["log_Qprime"]);x["Q_negative"]=max(0.,-x["log_Qprime"])
 I={k:trap(rr,k) for k in ("Qdot","log_Qprime","Q_positive","Q_negative","D","DB","n","nu_j","n_minus_nuj","J_over_A")}
 I["log_Q_endpoint"]=math.log(rr[-1]["Q"]/rr[0]["Q"]);I["log_Q_gap"]=I["log_Qprime"]-I["log_Q_endpoint"]
 I["Q_endpoint"]=rr[-1]["Q"]-rr[0]["Q"];I["Q_gap"]=I["Qdot"]-I["Q_endpoint"]
 pv={}
 for key in ("deformation_P","pressure_P","vortex_stretch_P","pressure_GA"):
  pv[key]={s:sum((b["t"]-a["t"])*(a[key][s]+b[key][s])/2 for a,b in zip(pp,pp[1:])) for s in ("net","positive","negative_magnitude")}
 f=next(root.rglob("triple_center_terminal.npz"))
 with open(f,"rb") as h:sha=hashlib.file_digest(h,"sha256").hexdigest()
 with np.load(f) as z:
  assert int(z["n"])==d["n"] and float(z["t"])==d["t"] and abs(float(z["nu"])-nu)<1e-15
  fields[tag]=z["u"].copy()
 summary[tag]=dict(n=d["n"],dt=d["dt"],steps=d["accepted_steps"],t=d["t"],terminal_sha=sha,first=rr[0],last=rr[-1],integrals=I,signs={k:sign(rr,k) for k in ("D","DB","n","n_minus_nuj","J_over_A","log_Qprime","Qdot","r_minus_rstar","P")},pressure_integrals_sampled=pv,pressure_first=pp[0],pressure_last=pp[-1],pressure_samples=len(pp),pressure_P_net_max_abs=max(abs(x["pressure_P"]["net"]) for x in pp),pressure_GA_net_max_abs=max(abs(x["pressure_GA"]["net"]) for x in pp),max_poisson_relative=max(x["Poisson_relative"] for x in pp),max_projection_relative=max(x["retained_projection_relative"] for x in pp),max_generated_nonlinear_outside_cut=max(x["generated_nonlinear_outside_cut_fraction"] for x in pp),record_sampled_count=sum(x["record_mask_sampled"] for x in rr),actual_record_membership_unknown=len(rr))
 data[tag]=dict(rows=rr,pressure=pp)
comp={}
for tag,stride in (("N32-half",2),("N48-spatial",1)):
 a=data["N32-primary"]["rows"];b=data[tag]["rows"][::stride];assert len(a)==len(b) and all(abs(x["t"]-y["t"])<1e-13 for x,y in zip(a,b))
 comp[tag]=dict(field_H2_relative=compare(fields["N32-primary"],fields[tag]),max_relative={k:max(rel(x[k],y[k]) for x,y in zip(a,b)) for k in ("E","Z","A","B","P","GA","H","DB","n","j","n_minus_nuj","AV","ZDelta2","Q","log_Qprime")},integral_difference={k:summary[tag]["integrals"][k]-summary["N32-primary"]["integrals"][k] for k in summary[tag]["integrals"]})
 assert comp[tag]["field_H2_relative"]<1e-3
out=dict(scope="Matched independent numerical Galerkin frozen rational center (not true triple-root box trajectory), all actual accepted rows; Q powers numerical, exact identities checked floating; full padded quadratic Poisson pressure 51 samples; no R3 proof",freeze=frozen,summary=summary,comparison=comp,data=data)
Path("triple_center_matched_post.json").write_text(json.dumps(out,indent=2));print("TRIPLE_CENTER_MATCHED_SUMMARY",json.dumps({k:v for k,v in out.items() if k!="data"}),flush=True)
