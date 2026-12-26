"""Actual matched triple-root CENTER read-only post-audit incl Q/threshold, pressure and signed channels."""
import json,math,hashlib
from pathlib import Path
from fractions import Fraction
import numpy as np
from triple_root_center_nemesis import Solver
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
def changes(rr,k):
 return [dict(left=a["t"],right=b["t"],left_value=a[k],right_value=b[k]) for a,b in zip(rr,rr[1:]) if a.get(k) is not None and b.get(k) is not None and ((a[k]<0<b[k]) or (b[k]<0<a[k]) or (a[k]==0 and b[k]!=0) or (a[k]!=0 and b[k]==0))]
def ortho_diag(x,nu):
 U,Z,A,B,P,GA=x["U"],x["Z"],x["A"],x["B"],x["P"],x["GA"];m=A/Z;c=Z/U;Delta=m-c;V=B/A-m;G=U*A-Z*Z;F=U*B-Z*A;ell=F/G;pi=c*m*V/Delta
 R2=x["C4_measured"]-ell*B+pi*A;J=GA-ell*P;assert R2>=-1e-8
 val=J/(A*Z);d=dict(Rnorm2=max(0.,R2),pi=pi,J_over_AZ=val,orthogonal_logQ_clock_contribution=2*val)
 if "Dprime_native" in x:
  Up=-2*nu*Z;Zp=x["Zprime"];Ap=x["Aprime"];Bp=x["Bprime"];Pp=x["Pprime"];GAp=x["GAprime"]
  Gp=Up*A+U*Ap-2*Z*Zp;Fp=Up*B+U*Bp-Zp*A-Z*Ap;ellp=(Fp-ell*Gp)/G;Jp=GAp-ellp*P-ell*Pp
  ds=(Jp/(A*Z)-val*(Ap/A+Zp/Z))/Z
  d.update(Jprime_native=Jp,J_over_AZ_s_native=ds,orthogonal_logQ_clock_contribution_s_native=2*ds)
 return d
def protected_diag(x,nu):
 U,Z,A,B,P,GA=x["U"],x["Z"],x["A"],x["B"],x["P"],x["GA"];m=A/Z;c=Z/U;Delta=m-c;V=B/A-m;gamma=c/m;n=x["n"];j=x["j"];Zp=x["Zprime"];Ap=x["Aprime"];mu=Zp/Z
 WJ=x["W"]+2*nu*(j-c)/Z;alt=2*n/Z-(5/3)*mu/Z;assert abs(WJ-alt)<1e-10
 d=dict(W_J=WJ,W_J_from_net=alt,W_J_protected_adjustment=2*nu*(j-c)/Z)
 if "Dprime_native" in x:
  Up=-2*nu*Z;Bp=x["Bprime"];Pp=x["Pprime"];GAp=x["GAprime"];mp=(Ap-m*Zp)/Z;cp=(Zp-c*Up)/U;gp=gamma*(cp/c-mp/m)
  np=GAp/A-GA*Ap/A**2-nu*(cp*(3-gamma)-c*gp);Vp=Bp/A-B*Ap/A**2-mp;dp=mp-cp;jp=Vp+2*Delta*dp/m-Delta**2*mp/m**2
  terms=[2*np/Z**2,-(10/3)*(Pp-nu*Ap)/Z**3,-mu/Z*WJ,(5/3)*(mu/Z)**2];WJs=sum(terms)
  alternate=x["W_s_native"]+2*nu*(jp-cp-mu*(j-c))/Z**2
  assert abs(WJs-alternate)<1e-9*max(1.,abs(WJs))
  d.update(W_J_s_native=WJs,W_J_s_signed_terms=terms,W_J_s_alternate=alternate,nprime_native=np,jprime_native=jp,cprime_native=cp)
 return d
whole=json.loads(next(Path("whole").rglob("triple_coupled_gradient_memory_0_4_record.json")).read_text());prior=json.loads(next(Path("gate").rglob("triple_center_matched_t4_post.json")).read_text());data={};summary={};fields={};frozen=None
for tag in tags:
 root=Path("parents")/tag;d=json.loads(next(root.rglob("triple_center_t5_history.json")).read_text());rr=d["rows"];pp=d["pressure"];nu=float(Fraction(d["freeze"]["nu"]))
 if frozen is None:frozen=d["freeze"]
 else:assert frozen==d["freeze"]
 assert d["reason"]=="target" and d["t"]==5 and d["anchor_time"]==4 and len(rr)==d["accepted_steps"]+1 and d["source_anchor_sha"]==prior["summary"][tag]["terminal_sha"]
 assert d["prior_accepted_steps"]==prior["data"][tag]["rows"][-1]["history_index"]
 for k in ("E","Z","A","B","P","GA","Q","W"):
  if k!="W":assert rel(rr[0][k],prior["summary"][tag]["last"][k])<1e-9
  else:assert rel(rr[0][k],prior["summary"][tag]["last"]["log_Qprime"]/prior["summary"][tag]["last"]["Z"])<1e-9
 assert all(abs(x["t"]-(4+i*d["dt"]))<1e-13 for i,x in enumerate(rr))
 M=max(v["Z"] for v in whole["rows"][tag]);assert whole["rows"][tag][-1]["t"]==4 and abs(whole["rows"][tag][-1]["Z"]-rr[0]["Z"])<1e-10
 for x in rr:
  M=max(M,x["Z"]);x.update(qdiag(x,nu,M))
  x.update(ortho_diag(x,nu));x.update(protected_diag(x,nu))
  x["Q_positive"]=max(0.,x["log_Qprime"]);x["Q_negative"]=max(0.,-x["log_Qprime"])
 I={k:trap(rr,k) for k in ("Qdot","log_Qprime","Q_positive","Q_negative","D","DB","n","nu_j","n_minus_nuj","J_over_A","W","J_over_AZ","orthogonal_logQ_clock_contribution")}
 I["W_J_ds"]=sum((b["s_energy_clock_sampled"]-a["s_energy_clock_sampled"])*(a["W_J"]+b["W_J"])/2 for a,b in zip(rr,rr[1:]))
 I["protected_2nuJ_overZ_ds"]=sum((b["s_energy_clock_sampled"]-a["s_energy_clock_sampled"])*nu*(a["j"]/a["Z"]+b["j"]/b["Z"]) for a,b in zip(rr,rr[1:]))
 I["log_UQ_endpoint"]=math.log(rr[-1]["U"]*rr[-1]["Q"]/(rr[0]["U"]*rr[0]["Q"]));I["W_J_identity_quadrature_gap"]=I["W_J_ds"]-I["protected_2nuJ_overZ_ds"]-I["log_UQ_endpoint"]
 I["W_J_regeneration_positive_discrete"]=sum(max(0.,b["W_J"]-a["W_J"]) for a,b in zip(rr,rr[1:]));I["W_J_regeneration_negative_discrete"]=sum(max(0.,a["W_J"]-b["W_J"]) for a,b in zip(rr,rr[1:]))
 I["K_regeneration_positive_discrete"]=sum(max(0.,b["K_memory"]-a["K_memory"]) for a,b in zip(rr,rr[1:]));I["K_regeneration_negative_discrete"]=sum(max(0.,a["K_memory"]-b["K_memory"]) for a,b in zip(rr,rr[1:]))
 I["W_ds"]=sum((b["s_energy_clock_sampled"]-a["s_energy_clock_sampled"])*(a["W"]+b["W"])/2 for a,b in zip(rr,rr[1:]))
 I["W_J_over_AZ_ds"]=sum((b["s_energy_clock_sampled"]-a["s_energy_clock_sampled"])*(a["J_over_AZ"]+b["J_over_AZ"])/2 for a,b in zip(rr,rr[1:]))
 I["W_regeneration_positive_discrete"]=sum(max(0.,b["W"]-a["W"]) for a,b in zip(rr,rr[1:]));I["W_regeneration_negative_discrete"]=sum(max(0.,a["W"]-b["W"]) for a,b in zip(rr,rr[1:]))
 I["orthogonal_J_over_AZ_regeneration_positive_discrete"]=sum(max(0.,b["J_over_AZ"]-a["J_over_AZ"]) for a,b in zip(rr,rr[1:]))
 I["orthogonal_J_over_AZ_regeneration_negative_discrete"]=sum(max(0.,a["J_over_AZ"]-b["J_over_AZ"]) for a,b in zip(rr,rr[1:]))
 I["log_Q_endpoint"]=math.log(rr[-1]["Q"]/rr[0]["Q"]);I["log_Q_gap"]=I["log_Qprime"]-I["log_Q_endpoint"]
 I["Q_endpoint"]=rr[-1]["Q"]-rr[0]["Q"];I["Q_gap"]=I["Qdot"]-I["Q_endpoint"]
 pv={}
 for key in ("deformation_P","pressure_P","vortex_stretch_P","pressure_GA"):
  pv[key]={s:sum((b["t"]-a["t"])*(a[key][s]+b[key][s])/2 for a,b in zip(pp,pp[1:])) for s in ("net","positive","negative_magnitude")}
 f=next(root.rglob("triple_center_t5_terminal.npz"))
 with open(f,"rb") as h:sha=hashlib.file_digest(h,"sha256").hexdigest()
 with np.load(f) as z:
  assert int(z["n"])==d["n"] and float(z["t"])==d["t"] and abs(float(z["nu"])-nu)<1e-15
  fields[tag]=z["u"].copy()
 g=Solver(d["n"]);N,_=g.nonlin(fields[tag]);N2=float(np.sum(abs(N)**2));x=rr[-1];phase=x["J"]/(math.sqrt(N2*x["Rnorm2"])) if N2*x["Rnorm2"]>0 else None
 pol=g.q**2-x["ell"]*g.q+x["pi"];Rf=pol*fields[tag];j_direct=float(np.sum((N.conj()*Rf).real));R2direct=float(np.sum(abs(Rf)**2));assert rel(j_direct,x["J"])<1e-8 and rel(R2direct,x["Rnorm2"])<1e-8
 native=[x for x in rr if "W_s_native" in x];event={k:changes(rr,k) for k in ("J_over_A","H_old","n_minus_nuj","D","DB","W","log_Qprime","r_minus_rstar","Zprime","Aprime","J1prime_native","J2prime_native","K_s_native_first_moments","K_memory","W_A")};event["W_s_true_native_samples"]=changes(native,"W_s_native");event["W_J_s_true_native_samples"]=changes(native,"W_J_s_native");event["J_over_AZ_s_native_samples"]=changes(native,"J_over_AZ_s_native")
 summary[tag]=dict(n=d["n"],dt=d["dt"],steps=d["accepted_steps"],t=d["t"],terminal_sha=sha,source_sha=d["source_anchor_sha"],terminal_phase=dict(Nnorm2=N2,Rnorm2=R2direct,J_direct=j_direct,phase=phase),event_brackets=event,W_min_sample=min(rr,key=lambda v:v["W"])["t"],native_W_J_s_range=[min(x["W_J_s_native"] for x in native),max(x["W_J_s_native"] for x in native)],native_W_s_range=[min(x["W_s_native"] for x in native),max(x["W_s_native"] for x in native)],first=rr[0],last=rr[-1],integrals=I,signs={k:sign(rr,k) for k in ("D","DB","n","n_minus_nuj","J_over_A","log_Qprime","Qdot","W","W_J","r_minus_rstar","P","Zprime","Aprime","J1prime_native","J2prime_native","K_s_native_first_moments","K_memory","W_A")},pressure_integrals_sampled=pv,pressure_first=pp[0],pressure_last=pp[-1],pressure_samples=len(pp),pressure_P_net_max_abs=max(abs(x["pressure_P"]["net"]) for x in pp),pressure_GA_net_max_abs=max(abs(x["pressure_GA"]["net"]) for x in pp),max_poisson_relative=max(x["Poisson_relative"] for x in pp),max_projection_relative=max(x["retained_projection_relative"] for x in pp),max_generated_nonlinear_outside_cut=max(x["generated_nonlinear_outside_cut_fraction"] for x in pp),record_sampled_count=sum(x["record_mask_sampled"] for x in rr),actual_record_membership_unknown=len(rr))
 data[tag]=dict(rows=rr,pressure=pp)
comp={}
for tag,stride in (("N32-half",2),("N48-spatial",1)):
 a=data["N32-primary"]["rows"];b=data[tag]["rows"][::stride];assert len(a)==len(b) and all(abs(x["t"]-y["t"])<1e-13 for x,y in zip(a,b))
 comp[tag]=dict(field_H2_relative=compare(fields["N32-primary"],fields[tag]),max_relative={k:max(rel(x[k],y[k]) for x,y in zip(a,b)) for k in ("E","Z","A","B","P","GA","H","DB","n","j","n_minus_nuj","AV","ZDelta2","Q","log_Qprime")},integral_difference={k:summary[tag]["integrals"][k]-summary["N32-primary"]["integrals"][k] for k in summary[tag]["integrals"]})
 assert comp[tag]["field_H2_relative"]<1e-3
out=dict(scope="Matched independent numerical Galerkin frozen rational center (not true triple-root box trajectory), all actual accepted rows; Q powers numerical, exact identities checked floating; full padded quadratic Poisson pressure 51 samples; no R3 proof",freeze=frozen,summary=summary,comparison=comp,data=data)
Path("triple_center_matched_t5_post.json").write_text(json.dumps(out,indent=2));print("TRIPLE_CENTER_MATCHED_T5_SUMMARY",json.dumps({k:v for k,v in out.items() if k!="data"}),flush=True)
