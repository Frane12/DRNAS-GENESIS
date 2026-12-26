"""Actual sampled extreme relative orthogonal contribution; no new dynamics.
Ell derivatives from existing native moment jets; r derivative finite secant only.
"""
import json,math
from pathlib import Path
NU=1e-8;Z0=1348.250064
def calc(x):
 E,Z,A,B=x["E"],x["Z"],x["A"],x["B"];U=2*E;P=x["P"];GA=x.get("P2",x.get("GA"));m=A/Z;V=x.get("V",B/A-m);c=Z/U;Delta=m-c
 G=U*A-Z*Z;F=U*B-Z*A;ell=F/G if G>0 else None;ellP=ell*P if ell is not None else None;J=GA-ellP if ellP is not None else None
 ok=ellP is not None and ellP>0;CN=GA/A-P/Z;D=CN-NU*V
 Up=-2*NU*Z;Zp=2*(P-NU*A);Ap=2*(GA-NU*B);mp=2*m*D;cp=(Zp*U-Z*Up)/U**2;Dp=mp-cp
 Vp=x.get("Vprime")
 if Vp is None and x.get("JE1prime") is not None:Vp=(x["JE1prime"]-Ap*V)/A
 ellp=Bp=None
 if Vp is not None and G>0:
  Bp=Ap*(m+V)+A*(mp+Vp);Gp=Up*A+U*Ap-2*Z*Zp;Fp=Up*B+U*Bp-Zp*A-Z*Ap;ellp=(Fp*G-F*Gp)/G**2
 AVp=Ap*V+A*Vp if Vp is not None else None;ZDelta2p=Zp*Delta**2+2*Z*Delta*Dp
 M=x.get("M_history_sampled_lower",x.get("M_segment_sampled_lower",None));X=M/Z0 if M is not None else None
 return dict(t=x["t"],n=x.get("n"),source_sha=x.get("source_sha",x.get("archive_sha")),E=E,Z=Z,A=A,B=B,P=P,GA=GA,ell=ell,ellP=ellP,J=J,Gamma=2*G*J if J is not None else None,r=-J/ellP if ok else None,r_defined=ok,common_GA_over_A=GA/A,ellP_over_A=ellP/A if ellP is not None else None,net=D,nuV=NU*V,AV=A*V,ZDelta2=Z*Delta**2,AV_prime=AVp,ZDelta2_prime=ZDelta2p,JE=A*V+Z*Delta**2,JE_prime=AVp+ZDelta2p if AVp is not None else None,ell_prime_native_moment_jet=ellp,B_prime_native_moment_jet=Bp,Vprime_native_moment_jet=Vp,M_sampled_lower=M,weighted_J=J/(A*X) if J is not None and X is not None else None)
def addslopes(rows):
 for i,x in enumerate(rows):
  a,b=rows[max(0,i-1)],rows[min(len(rows)-1,i+1)];dt=b["t"]-a["t"]
  x["r_secant"]=((b["r"]-a["r"])/dt) if dt>0 and a["r"] is not None and b["r"] is not None else None
  x["secant_span"]=[a["t"],b["t"]]
  x["P_secant"]=(b["P"]-a["P"])/dt if dt>0 else None;x["GA_secant"]=(b["GA"]-a["GA"])/dt if dt>0 else None
  if dt>0 and x["r_defined"] and x["ell_prime_native_moment_jet"] is not None:
   x["r_chain_with_numeric_P_GA_secants"]=-x["GA_secant"]/x["ellP"]+x["GA"]/x["ellP"]*(x["ell_prime_native_moment_jet"]/x["ell"]+x["P_secant"]/x["P"])
 return rows
def summary(rows):
 return dict(count=len(rows),first=rows[0],last=rows[-1],r_min=min(x["r"] for x in rows if x["r_defined"]),r_max=max(x["r"] for x in rows if x["r_defined"]),r_secant_positive=sum(x["r_secant"] is not None and x["r_secant"]>0 for x in rows),r_secant_negative=sum(x["r_secant"] is not None and x["r_secant"]<0 for x in rows),J_negative=sum(x["J"] is not None and x["J"]<0 for x in rows),Gamma_negative=sum(x["Gamma"] is not None and x["Gamma"]<0 for x in rows),AV_prime_positive=sum(x["AV_prime"] is not None and x["AV_prime"]>0 for x in rows),ZDelta2_prime_positive=sum(x["ZDelta2_prime"]>0 for x in rows),net_positive=sum(x["net"]>0 for x in rows))
base=Path(__file__).parent
hist=json.loads((base/"EXTREME-N384-HISTORICAL-ORTHO-OUTCOME.json").read_text())
known=[x for lane in hist["lanes"] for x in lane["rows"]]
extra=json.loads((base/"EXTREME-ENERGY-CENTERED-VISCOSITY-ANCHORS.json").read_text())["anchors"]
for x in extra:
 if x["t"]<.08385:
  # Exact actual anchor source moments; historical record lower is its sampled Z.
  x=dict(x,M_segment_sampled_lower=x["Z"]);known.append(x)
known=list({round(x["t"],12):x for x in known}.values())
out={}
for tag in ("N384-primary","N384-half","N448-spatial"):
 terminal=json.loads(next((Path("parents")/tag).rglob("terminal.json")).read_text());rr=[dict(x,n=terminal["n"]) for x in terminal["rows"]]
 vals=addslopes([calc(x) for x in rr]);out[tag]=dict(rows=vals,summary=summary(vals),source_anchor=terminal["anchor_sha256"],accepted_steps=terminal["accepted_steps"],dt=terminal["dt"])
 if tag=="N384-primary":
  allrows=sorted([calc(x) for x in known]+[calc(x) for x in rr],key=lambda x:x["t"]);addslopes(allrows)
  # sparse older physical source chronology, no interpolation or duplicated overlap.
  assert len({round(x["t"],12) for x in allrows})==len(allrows)
  out["selected_complete_moment_history"]=dict(rows=allrows,summary=summary(allrows),scope="Only older actual saved fields with verified complete E,Z,A,B,P,GA moments; missing earlier scalar record rows not reconstructed")
Path("extreme_relative_history.json").write_text(json.dumps(out,indent=2));print("EXTREME_RELATIVE_HISTORY_SUMMARY",json.dumps({k:{a:b for a,b in v.items() if a!="rows"} for k,v in out.items()}),flush=True)
