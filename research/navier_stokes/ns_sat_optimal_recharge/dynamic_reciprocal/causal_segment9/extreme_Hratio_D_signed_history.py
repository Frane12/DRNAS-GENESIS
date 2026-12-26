"""Read-only signed normalized H=A/Z³, D=(log H)' actual full native accepted history.
No time integration, no interpolation of earlier missing states; native D' uses
actual P',GA',B' only on proven stored tangent anchors. Dense D' finite secants
clearly separate. Old H=P−nu A, old D=nu A preserved.
"""
import json,math
from pathlib import Path
NU=1e-8
def read(p,n):return json.loads(next(Path(p).rglob(n)).read_text())
def ratio(x):
 Z,A,B,P,GA=x["Z"],x["A"],x["B"],x["P"],x.get("GA",x.get("P2"))
 Zp=2*(P-NU*A);Ap=2*(GA-NU*B)
 s=[2*GA/A,-6*P/Z,-2*NU*B/A,6*NU*A/Z];D=sum(s);Dm=Ap/A-3*Zp/Z
 assert abs(D-Dm)<1e-9*max(1.,abs(D),abs(Dm))
 return dict(t=x["t"],E=x["E"],Z=Z,A=A,B=B,P=P,GA=GA,Zprime=Zp,Aprime=Ap,H_ratio=A/Z**3,D_log_H=D,D_log_H_from_moments=Dm,D_signed_terms=s,H_old=P-NU*A,D_old=NU*A)
def native(x,t):
 a=ratio(x);Z,A,B,P,GA=a["Z"],a["A"],a["B"],a["P"],a["GA"];Ap=a["Aprime"];Zp=a["Zprime"]
 vals=[]
 for k in t["two_scales"]:
  Bp=k["Bprime"] if "Bprime" in k else k["first_moments"][3]
  Pp=k["Pprime"];GAp=k["GAprime"]
  s=[2*GAp/A,-2*GA*Ap/A**2,-6*Pp/Z,6*P*Zp/Z**2,-2*NU*Bp/A,2*NU*B*Ap/A**2,6*NU*Ap/Z,-6*NU*A*Zp/Z**2]
  vals.append(dict(epsilon=k["epsilon"],Pprime=Pp,GAprime=GAp,Bprime=Bp,Dprime_native=sum(s),Dprime_signed_terms=s,rprime=k["rprime"]))
 rel=abs(vals[0]["Dprime_native"]-vals[1]["Dprime_native"])/max(1.,abs(vals[0]["Dprime_native"]),abs(vals[1]["Dprime_native"]));assert rel<1e-7
 return dict(a,source_sha=t["source_sha"],Dprime_native=vals[0]["Dprime_native"],scales=vals,relative_scale_error=rel)
older=read("older","extreme_relative_history.json")
matches=[read("matched65","matched_signed_08665.json"),read("matched75","matched_signed_08675.json"),read("matched85","matched_signed_08685.json")]
assert all(m["ready"] for m in matches)
rows={};summ={}
for tag in ("N384-primary","N384-half","N448-spatial"):
 raw=list(older[tag]["rows"])
 for i,mm in enumerate(matches):
  nr=mm["rows"][tag]
  assert abs(raw[-1]["t"]-nr[0]["t"])<1e-13
  for k in ("E","Z","A","B","P","GA"):assert abs(raw[-1][k]-nr[0][k])<1e-8*max(1.,abs(raw[-1][k]))
  if i>0:assert matches[i-1]["summary"][tag]["terminal_sha"]==mm["summary"][tag]["source_sha"]
  raw.extend(nr[1:])
 rr=[ratio(x) for x in raw]
 for i,x in enumerate(rr):
  a,b=rr[max(0,i-1)],rr[min(len(rr)-1,i+1)];x["Dprime_numeric_secant"]=(b["D_log_H"]-a["D_log_H"])/(b["t"]-a["t"]);x["Dprime_secant_span"]=[a["t"],b["t"]]
 q=sum((b["t"]-a["t"])*(a["D_log_H"]+b["D_log_H"])/2 for a,b in zip(rr,rr[1:]));end=math.log(rr[-1]["H_ratio"]/rr[0]["H_ratio"])
 rows[tag]=rr;summ[tag]=dict(count=len(rr),first=rr[0],last=rr[-1],D_min=min(x["D_log_H"] for x in rr),D_max=max(x["D_log_H"] for x in rr),D_negative=sum(x["D_log_H"]<0 for x in rr),D_positive=sum(x["D_log_H"]>0 for x in rr),Dprime_secant_min=min(x["Dprime_numeric_secant"] for x in rr),Dprime_secant_max=max(x["Dprime_numeric_secant"] for x in rr),Dprime_secant_negative=sum(x["Dprime_numeric_secant"]<0 for x in rr),integral_D_trapezoid=q,log_H_endpoint=end,quadrature_error=q-end)
sparse=[ratio(x) for x in older["selected_complete_moment_history"]["rows"] if x["t"]<rr[0]["t"]-1e-13]
# Prior exact native tangent artifacts at their own verified primary SHA/time.
ts=[read("native35","extreme_relative_second_tangent.json"),read("native65","extreme_relative_third_tangent.json"),read("native75","extreme_relative_second_tangent_08675.json"),read(".","extreme_relative_second_tangent_08685.json")]
nd=[]
for i,t in enumerate(ts):
 match=matches[max(0,i-1)]
 raw=match["summary"]["N384-primary"]["first" if i==0 else "last"]
 expected=match["summary"]["N384-primary"]["source_sha" if i==0 else "terminal_sha"]
 assert abs(t["t"]-raw["t"])<1e-13 and t["source_sha"]==expected
 nd.append(native(raw,t))
comparison={k:{m:abs(v[m]-summ["N384-primary"][m]) for m in ("integral_D_trapezoid","log_H_endpoint","quadrature_error")} for k,v in summ.items() if k!="N384-primary"}
out=dict(scope="Exact native Galerkin identities evaluated floating; dense derivatives finite secants, genuine native D' only verified stored tangent anchors; sparse earlier moment samples not interpolated; periodic numerical, no R3 proof",dense=rows,summary=summ,sparse_older_actual=sparse,native_Dprime=nd,comparison=comparison)
Path("extreme_Hratio_D_signed_history.json").write_text(json.dumps(out,indent=2));print("EXTREME_HRATIO_D_SUMMARY",json.dumps({k:v for k,v in out.items() if k!="dense"}),flush=True)
