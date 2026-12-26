"""Sharpen rigorous signed orthogonal source enclosure using shared Gram ratio and exact transport cancellation; no new evolution."""
from fractions import Fraction as F
import json,sys,math
from pathlib import Path
sys.set_int_max_str_digits(0);S=10**14
def dec(x):
 if isinstance(x,dict):
  if set(x)=={"exact","preview"}:return F(x["exact"])
  return {k:dec(v) for k,v in x.items()}
 if isinstance(x,list):return [dec(v) for v in x]
 return x
def enc(x):
 if isinstance(x,F):return {"exact":str(x),"preview":float(x)}
 if isinstance(x,dict):return {k:enc(v) for k,v in x.items()}
 if isinstance(x,(tuple,list)):return [enc(v) for v in x]
 return x
def up(x):return F(-(-x.numerator*S//x.denominator),S)
def dn(x):return F(x.numerator*S//x.denominator,S)
gate=dec(json.loads(next(Path("parent").rglob("p4_tight_record_gate.json")).read_text()));gram=dec(json.loads(next(Path("parent").rglob("p4_gram_delta_K_audit.json")).read_text()))
assert len(gate["slabs"])==len(gram["slabs"])==1884
rows=[];total={str(k):{"J_over_A":F(0),"J_over_AX":F(0),"raw_J":F(0),"old_J_over_AX":F(0)} for k in (F(1,2),F(1))}
for q,r in zip(gate["slabs"],gram["slabs"]):
 assert (q["start"],q["end"])==(r["start"],r["end"]) and r["Gram_lower"]>0
 h=q["end"]-q["start"];G0=r["Gram_lower"];Ul,Uh=2*q["Elo"],2*q["Ehi"];Zl,Zh=q["Zlo"],q["Zhi"];Ml,Mh=q["Mlo"],q["Mhi"];Bh=q["Bhi"];Xl=Ml/gate["Z0"]
 row=dict(start=q["start"],end=q["end"],segment=q["segment"],Gram_lower=G0,old_delta_lower=r["delta"][0],new_delta_lower=dn(G0/(G0+Zh**2)),gates={})
 for k in (F(1,2),F(1)):
  key=str(k);Omega=r["OmegaK"] if k==F(1,2) else r["OmegaK1"]
  # Conditional on actual K>k: G=UA−Z²>k M²−Z².
  G=max(G0,k*Ml**2-Zh**2);assert G>0
  Alo=max(r["A"][0],(Zl**2+G)/Uh,k*Ml**2/Uh);Ahi=r["A"][1]
  assert Alo<=Ahi or Omega=="inactive"
  if Omega=="inactive":
   row["gates"][key]=dict(Omega=Omega,J_over_A=[F(0),F(0)],ratio_upper=None);continue
  # Exact monotonicity at fixed Z: v/δ=(BZU²/(Z²+G)^2−1)*(1+Z²/G)
  # decreases as G increases on admissible v>=0, increases with B,U.
  # At G=Glo, rewritten ratio = B U² Z/[G(Z²+G)]−1−Z²/G.
  # When Zl²≥G, it is decreasing in Z for all Z≥Zl.
  if Zl**2>=G:
   ratio=Bh*Uh**2*Zl/(G*(Zl**2+G))-1-Zl**2/G
   mode="joint monotone Z"
  else:
   ratio=Bh*Uh**2*Zh/(G*(Zl**2+G))-1-Zl**2/G
   mode="joint interval Z"
  assert ratio>=0
  oldratio=r["v"][1]/r["delta"][0]
  ratio=up(min(oldratio,ratio))
  # Full incompressible equations: <N,L²u>=<ΔN,Δu>.
  # Pressure projection drops, transport cancels exactly, remaining two
  # terms Δu·∇u and 2∂u:∂²u bounded jointly by 3||∇u||∞ A.
  GAoverA=min(max(abs(x) for x in q["GA"])/Alo,3*q["Ginf"])
  PoverZ=min(max(abs(x) for x in q["P"])/Zl,q["Ginf"])
  JA=up(min(r["J_over_A"][1],GAoverA+(1+ratio)*PoverZ))
  assert JA>=0
  total[key]["J_over_A"]+=h*JA;total[key]["J_over_AX"]+=h*JA/Xl;total[key]["raw_J"]+=h*JA*Ahi;total[key]["old_J_over_AX"]+=h*r["J_over_A"][1]/Xl
  row["gates"][key]=dict(Omega=Omega,Gram_conditional=G,ratio_upper=ratio,old_ratio_upper=oldratio,ratio_bound_mode=mode,GAoverA_upper=GAoverA,PoverZ_upper=PoverZ,J_over_A=[-JA,JA])
 rows.append(row)
out=dict(scope="Exact whole-slab two K masks on actual periodic P4 through .1884; no sign theorem, no R3 transfer or extra physical D3",slabs=rows,totals=total,min_correlated_delta=min(r["new_delta_lower"] for r in rows),max_ratio={str(k):max(r["gates"][str(k)]["ratio_upper"] for r in rows if r["gates"][str(k)]["ratio_upper"] is not None) for k in (F(1,2),F(1))})
Path("p4_orthogonal_ratio_sharpen.json").write_text(json.dumps(enc(out),indent=2));print("P4_ORTHO_RATIO_SHARP_SUMMARY",json.dumps(enc({k:v for k,v in out.items() if k!="slabs"})),flush=True)
