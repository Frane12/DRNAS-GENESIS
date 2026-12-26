"""Read-only narrower K masks on actual compact trajectory; sampled historical record lower, not continuum M."""
import argparse,json
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument("--root",required=True);a=p.parse_args()
o=json.loads(next(Path(a.root).rglob("terminal.json")).read_text());rr=[]
for x in o["rows"]:
 E,Z,A,B,P=(x[k] for k in ("E","Z","A","B","P"));U=2*E;G=U*A-Z*Z;F=U*B-Z*A;M=x["M_history_sampled_lower"];X=M/1348.250064;K=U*A/M**2
 if G<=0:rr.append(dict(t=x["t"],status="degenerate G"));continue
 GA=x["P2"];J=GA-F/G*P;Gamma=2*(G*GA-F*P);V=B/A-A/Z
 rr.append(dict(t=x["t"],step=x["step"],n=o["n"],E=E,Z=Z,A=A,B=B,M_sampled_lower=M,K_sampled_upper=K,OmegaK_half_sampled=K>.5,OmegaK_one_sampled=K>1,P=P,GA=GA,G=G,V=V,ellP=F/G*P,raw_J=J,J_over_A=J/A,J_over_AX=J/A/X,Gamma=Gamma))
out=dict(reason=o["reason"],steps=o["accepted_steps"],n=o["n"],dt=o["dt"],rows=rr)
if all("J_over_AX" in x for x in rr):
 out.update(first=rr[0],last=rr[-1],positive_Gamma=sum(x["Gamma"]>0 for x in rr),negative_Gamma=sum(x["Gamma"]<0 for x in rr))
 for k,mask in [("half","OmegaK_half_sampled"),("one","OmegaK_one_sampled")]:
  I={}
  for field in ("Gamma","J_over_A","J_over_AX"):
   for mode in ("signed","positive","negative"):
    def val(x):
     v=x[field];return (v if mode=="signed" else max(v,0.) if mode=="positive" else max(-v,0.))*x[mask]
    I[field+"_"+mode]=sum((b["t"]-a["t"])*(val(a)+val(b))/2 for a,b in zip(rr,rr[1:]))
  out["K_"+k+"_sampled_integrals"]=I
Path("extreme_K_sampled_audit.json").write_text(json.dumps(out,indent=2));print("EXTREME_K_SAMPLED_SUMMARY",json.dumps({k:v for k,v in out.items() if k!="rows"}),flush=True)
