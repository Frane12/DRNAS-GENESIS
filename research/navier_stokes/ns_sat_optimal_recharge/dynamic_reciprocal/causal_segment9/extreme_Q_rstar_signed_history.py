"""Actual read-only Q=A/Z^(5/3), r-r* and signed log budget on native dense history.
No PDE, no interpolation, sampled maximum lower only. Exact algebra evaluated floating.
"""
import json,math
from pathlib import Path
NU=1e-8;Z0=1348.250064
def read(p,n):return json.loads(next(Path(p).rglob(n)).read_text())
def calc(x,M):
 E,Z,A,B,P,GA=x["E"],x["Z"],x["A"],x["B"],x["P"],x.get("GA",x.get("P2"));U=2*E;G=U*A-Z*Z;F=U*B-Z*A;ell=F/G;m=A/Z;b=B/A;p=P/Z
 Zp=2*(P-NU*A);Ap=2*(GA-NU*B);D=Ap/A-3*Zp/Z
 Q=A/Z**(5/3);lq=Ap/A-(5/3)*Zp/Z;lq2=D+(4/3)*Zp/Z
 terms=[2*GA/A,-(10/3)*P/Z,-2*NU*B/A,(10/3)*NU*m]
 assert abs(lq-lq2)<1e-10*max(1.,abs(lq)) and abs(sum(terms)-lq)<1e-10*max(1.,abs(lq))
 r=rs=diff=threshold=None
 if P>0 and ell>0:
  r=1-GA/(ell*P);rs=1-m/ell*(5/3+NU*(b-5*m/3)/p);diff=r-rs;threshold=2*(ell/m)*p*(rs-r)
  assert abs(threshold-lq)<1e-10*max(1.,abs(lq))
 sample_record=abs(Z-M)<=1e-11*max(1.,M)
 return dict(t=x["t"],E=E,Z=Z,A=A,B=B,P=P,GA=GA,H_ratio=A/Z**3,D_log_H=D,Q=Q,Qdot=Q*lq,log_Qprime=lq,log_Qprime_signed=terms,log_Qprime_D_and_Z=[D,4/3*Zp/Z],p=p,b=b,m=m,G=G,Fpair=F,Fpair_over_P=F/P if P!=0 else None,ell=ell,ellP=ell*P,J=GA-ell*P,r=r,rstar=rs,r_minus_rstar=diff,threshold_identity=threshold,M_sampled_lower=M,record_mask_sampled=sample_record,K_sampled_upper=U*A/M**2,K_sampled_above_half=U*A/M**2>.5,K_sampled_above_one=U*A/M**2>1,actual_continuous_record_membership="unknown")
def trap(rr,k):return sum((b["t"]-a["t"])*(a[k]+b[k])/2 for a,b in zip(rr,rr[1:]))
rhist=read("ratio","extreme_Hratio_D_signed_history.json");old=read("older","extreme_relative_history.json");matches=[read("m65","matched_signed_08665.json"),read("m75","matched_signed_08675.json"),read("m85","matched_signed_08685.json")]
sparse=[];M=Z0
for x in old["selected_complete_moment_history"]["rows"]:
 if x["t"]>=rhist["dense"]["N384-primary"][0]["t"]-1e-13:continue
 M=max(M,x["Z"],x.get("M_sampled_lower") or 0);sparse.append(calc(x,M))
data={};summ={}
for tag in ("N384-primary","N384-half","N448-spatial"):
 raw=list(old[tag]["rows"])
 for j,m in enumerate(matches):
  nr=m["rows"][tag];assert abs(raw[-1]["t"]-nr[0]["t"])<1e-13
  for k in ("E","Z","A","B","P","GA"):assert abs(raw[-1][k]-nr[0][k])<1e-8*max(1.,abs(raw[-1][k]))
  if j:assert matches[j-1]["summary"][tag]["terminal_sha"]==m["summary"][tag]["source_sha"]
  raw.extend(nr[1:])
 assert len(raw)==len(rhist["dense"][tag]);rr=[];M0=M
 for x,y in zip(raw,rhist["dense"][tag]):
  assert abs(x["t"]-y["t"])<1e-13 and all(abs(x[k]-y[k])<1e-8*max(1.,abs(x[k])) for k in ("E","Z","A","B","P","GA"))
  M0=max(M0,x["Z"],x.get("M_sampled_lower") or x.get("M_history_sampled_lower") or 0);r=calc(x,M0)
  assert abs(r["D_log_H"]-y["D_log_H"])<1e-9
  r["log_Qprime_positive"]=max(0.,r["log_Qprime"]);r["log_Qprime_negative_magnitude"]=max(0.,-r["log_Qprime"])
  rr.append(r)
 I={k:trap(rr,k) for k in ("log_Qprime","log_Qprime_positive","log_Qprime_negative_magnitude","Qdot")}
 end=math.log(rr[-1]["Q"]/rr[0]["Q"])
 I.update(log_Q_endpoint=end,log_Q_quadrature_error=I["log_Qprime"]-end,Q_endpoint_change=rr[-1]["Q"]-rr[0]["Q"],Q_quadrature_error=I["Qdot"]-(rr[-1]["Q"]-rr[0]["Q"]))
 signs={k:{s:sum((x[k]>0 if s=="positive" else x[k]<0 if s=="negative" else x[k]==0) for x in rr if x[k] is not None) for s in ("positive","negative","zero")} for k in ("log_Qprime","Qdot","r_minus_rstar","P")}
 summ[tag]=dict(count=len(rr),first=rr[0],last=rr[-1],integrals=I,signs=signs,record_mask_sampled_count=sum(x["record_mask_sampled"] for x in rr),K_sampled_above_half=sum(x["K_sampled_above_half"] for x in rr),K_sampled_above_one=sum(x["K_sampled_above_one"] for x in rr),actual_record_membership_unknown=len(rr),rstar_min=min(x["rstar"] for x in rr if x["rstar"] is not None),rstar_max=max(x["rstar"] for x in rr if x["rstar"] is not None));data[tag]=rr
 out=dict(scope="Exact native Galerkin algebra evaluated floating, noninteger Q powers and trapezoidal sums numerical not continuum interval certification; only sampled M lower, true record undecided; no PDE replay",dense=data,sparse_older_actual=sparse,summary=summ)
Path("extreme_Q_rstar_signed_history.json").write_text(json.dumps(out,indent=2));print("EXTREME_Q_RSTAR_SUMMARY",json.dumps({k:v for k,v in out.items() if k!="dense"}),flush=True)
