"""Exact low-shell causal Duhamel law, numerical integration only from actual signed native rows."""
import json,math
from fractions import Fraction
from pathlib import Path
from triple_root_center_nemesis import exact_initial, dot
tail=json.loads(next(Path("tail").rglob("high_tail_triple.json")).read_text())
U0=sum(dot(v,v) for k,v in exact_initial()[0].items() if dot(k,k)==1)
nu=float(exact_initial()[1]);print("EXACT_LOW_SHELL_INITIAL",str(U0))
gates=[json.loads(next(Path("gate"+str(i)).rglob("*.json")).read_text()) for i in range(1,6)]
assert all(x["freeze"]==gates[0]["freeze"] for x in gates)
out={};summ={}
for tag in gates[0]["data"]:
 raw=[];prev=None
 for g in gates:
  m=g["summary"][tag]
  if prev is not None:assert prev==m["source_sha"]
  prev=m["terminal_sha"];rows=g["data"][tag]["rows"];raw.extend(rows if not raw else rows[1:])
 rr=[];UL=float(U0);I0=0.;Iflux=0.;Icost=0.
 for x in raw:
  t=x["t"];U=x["U"];Z=x["Z"];c=Z/U;lo=x["shell_signed"][0][0];hi=sum(v[0] for v in x["shell_signed"][1:]);assert abs(lo+hi)<1e-10
  if rr:
   a=rr[-1];h=t-a["t"];assert h>0
   # Integrating-factor trapezoid under the exact linear low-shell equation, NOT field interpolation.
   I0+=h*(a["integrating_factor_source"]+2*math.exp(2*nu*t)*lo)/2;UL=math.exp(-2*nu*t)*(float(U0)+I0)
  F=1-UL/U;cov=(c-1)*UL/U;flux=hi/U;cost=nu*cov
  assert -1e-5<F<1.00001
  if rr:
   a=rr[-1];Iflux+=h*(a["flux"]+flux)/2;Icost+=h*(a["viscous_cost_rate"]+cost)/2
  y=dict(t=t,U=U,Z=Z,c=c,UL_Duhamel_numeric=UL,F_Duhamel_numeric=F,covariance_Duhamel_numeric=cov,integrating_factor_source=2*math.exp(2*nu*t)*lo,flux=flux,viscous_cost_rate=cost,flux_integral=Iflux,cost_integral=Icost,identity_residual=Iflux-Icost-(F-(rr[0]["F_Duhamel_numeric"] if rr else F))/2)
  rr.append(y)
 ends={str(i):next(x for x in rr if abs(x["t"]-i)<1e-12) for i in range(6)}
 E=[]
 for r in tail["intervals"]:
  a,b=ends[str(r["a"])],ends[str(r["b"])]
  assert 1<r["right"]["R"]<2
  d=dict(a=r["a"],b=r["b"],integral_flux=b["flux_integral"]-a["flux_integral"],integral_cost_Duhamel=b["cost_integral"]-a["cost_integral"],deltaF_Duhamel=b["F_Duhamel_numeric"]-a["F_Duhamel_numeric"])
  if tag=="N48-spatial":d.update(deltaF_actual=r["deltaF"],flux_actual=r["sampled_signed_flux"],cost_from_actual_endpoint=r["viscous_covariance_integral_from_balance_proxy"],error_deltaF=d["deltaF_Duhamel"]-r["deltaF"],error_cost=d["integral_cost_Duhamel"]-r["viscous_covariance_integral_from_balance_proxy"])
  E.append(d)
 out[tag]=rr;summ[tag]=dict(count=len(rr),ends=ends,intervals=E,max_abs_identity_residual=max(abs(x["identity_residual"]) for x in rr))
result=dict(scope="Exact low λ=1 Duhamel equation, source from every actual native signed shell row, trapezoid time integration only; reconstructed low stock is numerical (not intermediate saved field). Full nonlinear transfers signed. No R3 or actual C claim.",Ulow0_exact=str(U0),summary=summ,rows=out)
Path("low_shell_duhamel_actual.json").write_text(json.dumps(result,indent=2));print("LOW_SHELL_DUHAMEL_ACTUAL",json.dumps({k:v for k,v in result.items() if k!="rows"}),flush=True)
