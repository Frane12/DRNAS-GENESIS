#!/usr/bin/env python3
"""Read-only weighted clipped record ledger from three accepted native local controls.
No fields are evolved or invented. Exact continuous identities are documented separately;
every numeric integral below is an accepted-sample quadrature, not a continuum bound.
"""
import json, math, sys
from pathlib import Path
NU=1e-8;Z0=1348.250064;E0=50.005008;KAPPA=1.0
T0=0.08895;T1=0.08925
TAGS=("N448-primary","N448-local-half","N512-local-spatial")
TIMES=(.08905,.08915,.08925)
def read(folder,name):
 return json.loads(next(Path(folder).rglob(name)).read_text())
def close(a,b,tol=2e-8):
 assert abs(a-b)<=tol*max(1.,abs(a),abs(b)),(a,b)
def signs(values):
 return dict(positive=sum(x>0 for x in values),negative=sum(x<0 for x in values),zero=sum(x==0 for x in values))
def row(x,kap):
 U=2*x["E"];Z=x["Z"];A=x["A"];B=x["B"];P=x["P"];GA=x["P2"];M=x["M_history_sampled_lower"];X=M/Z0
 assert math.isfinite(M) and M>=Z-1e-10*max(1.,Z)
 c=Z/U;m=A/Z;g=c/m;j=x["JE"]/A;n=GA/A-NU*c*(3-g);K=U*A/M**2
 L=max(math.log(K/kap),0.);chiK=int(K>kap);Up=-2*NU*Z;Zp=2*(P-NU*A);Ap=2*(GA-NU*B)
 Bp=x["B_prime"];jprime=x["JE_prime"]/A-j*Ap/A;cp=Zp/U-c*Up/U;mp=Ap/Z-m*Zp/Z
 for a,b in [(Ap,x["A_prime"]),(Zp,x["Z_prime"]),(j,x["JE_over_A"]),(n,x["n_source"]),(GA,x["GA"]),(K,x["K_sampled_upper"]),(X,x["X_sampled"]),(n-NU*j,(Ap/A+Up/U)/2),(j,B/A-2*c+c*c/m)]:
  close(a,b)
 W_terms=[2*GA/(A*Z),-2*NU*B/(A*Z),-10*P/(3*Z**2),10*NU*A/(3*Z**2)]
 W=sum(W_terms);WJ_terms=W_terms+[2*NU*j/Z,-2*NU*c/Z];WJ=sum(WJ_terms)
 close(W,x["W"]);close(WJ,x["W_J"]);close(Z*WJ,2*n-(5/3)*Zp/Z)
 obs_record=int(abs(M-Z)<=1e-10*max(1.,M) and Zp>0)
 Xp_proxy=obs_record*Zp/Z0
 fields=dict(t=x["t"],U=U,Z=Z,A=A,B=B,P=P,GA=GA,M_history_sampled_lower=M,X=X,K_sampled_upper=K,L_clip_sampled=L,chiK_sampled=chiK,kap=kap,Up=Up,Zp=Zp,Ap=Ap,Bp=Bp,j=j,jprime=jprime,c=c,cprime=cp,m=m,mprime=mp,n=n,W=W,WJ=WJ,W_terms=W_terms,WJ_terms=WJ_terms,obs_record=obs_record,Xp_if_current_record_proxy=Xp_proxy,
  weighted_n=chiK*n/X,weighted_paid_cost=chiK*NU*j/X,weighted_W=chiK*Z*W/X,weighted_WJ=chiK*Z*WJ/X,weighted_Z_log=chiK*Zp/(Z*X),record_term_dt_proxy=(2*chiK+L)*Xp_proxy/X**2)
 return fields
def ledger(rows):
 rr=[row(x,KAPPA) for x in rows]
 assert all(r["chiK_sampled"]==1 for r in rr),"activation crossing requires separate slice, no manufactured crossing"
 assert all(r["obs_record"] for r in rr),"not a sampled record; dt proxy not permitted without explicit masks"
 assert all(b["X"]>=a["X"] for a,b in zip(rr,rr[1:]))
 # No reset: prefix holds actual global M and immutable Z0. The I_... values below
 # mean increment from original local common anchor only, preceding source missing.
 sums={k:0. for k in ("weighted_n","weighted_paid_cost","weighted_W","weighted_WJ","weighted_Z_log","record_term_dt_proxy","record_stieltjes","record_stieltjes_chi","record_stieltjes_L","sample_product_logAU","sample_product_record_log","sample_product_weight_change")}
 a0=rr[0];rr[0]["cumulative_from_local_anchor"]=dict(sums);steps=[]
 for a,b in zip(rr,rr[1:]):
  h=b["t"]-a["t"];assert h>0
  for k in ("weighted_n","weighted_paid_cost","weighted_W","weighted_WJ","weighted_Z_log","record_term_dt_proxy"):
   sums[k]+=h*(a[k]+b[k])/2
  # Only actual sample increments; no interpolation of fields or invented times.
  # As both sampled endpoint gates active, discrete clipped log increment equals
  # delta log(UA)-2 delta log X. This is a finite endpoint algebraic check,
  # separate from trapezoid approximation of the continuous Stieltjes integral.
  dInv=1/b["X"]-1/a["X"];wbar=(1/a["X"]+1/b["X"])/2;Lbar=(a["L_clip_sampled"]+b["L_clip_sampled"])/2
  dlogUA=math.log((b["U"]*b["A"])/(a["U"]*a["A"]))
  dlogX=math.log(b["X"]/a["X"])
  sums["record_stieltjes_chi"]+=-2*dInv;sums["record_stieltjes_L"]+=-Lbar*dInv
  sums["record_stieltjes"]+=-(2+Lbar)*dInv
  sums["sample_product_logAU"]+=wbar*dlogUA
  sums["sample_product_record_log"]+=2*wbar*dlogX
  sums["sample_product_weight_change"]+=-Lbar*dInv
  # These are finite interval signed secants, NOT instantaneous GA'/P' nor W'/'J'.
  steps.append(dict(t0=a["t"],t1=b["t"],GA_secant=(b["GA"]-a["GA"])/h,P_secant=(b["P"]-a["P"])/h,W_secant=(b["W"]-a["W"])/h,WJ_secant=(b["WJ"]-a["WJ"])/h,n_secant=(b["n"]-a["n"])/h))
  endpoint=b["L_clip_sampled"]/b["X"]-a0["L_clip_sampled"]/a0["X"]
  b["cumulative_from_local_anchor"]=dict(sums,weighted_endpoint_change=endpoint,
   weighted_ledger_defect_stieltjes=2*(sums["weighted_n"]-sums["weighted_paid_cost"])-endpoint-sums["record_stieltjes"],
   weighted_ledger_defect_dt_mask_proxy=2*(sums["weighted_n"]-sums["weighted_paid_cost"])-endpoint-sums["record_term_dt_proxy"],
   WJ_identity_integral_defect=2*sums["weighted_n"]-sums["weighted_WJ"]-(5/3)*sums["weighted_Z_log"],
   discrete_sample_endpoint_identity_defect=sums["sample_product_logAU"]-endpoint-sums["sample_product_record_log"]-sums["sample_product_weight_change"])
  assert abs(b["cumulative_from_local_anchor"]["discrete_sample_endpoint_identity_defect"])<1e-11
 final=rr[-1]["cumulative_from_local_anchor"]
 # Signed endpoint direction and actual native moment derivative signs, no clipping.
 return dict(first=rr[0],last=rr[-1],steps=len(steps),all_active_sampled=True,all_current_growing_record_samples=True,integrals=final,
  max_abs_weighted_defect_stieltjes=max(abs(r.get("cumulative_from_local_anchor",{}).get("weighted_ledger_defect_stieltjes",0.)) for r in rr),
  sign={k:signs([r[k] for r in rr]) for k in ("P","GA","Ap","Bp","Zp","Up","j","jprime","n","W","WJ","weighted_n","weighted_paid_cost")},
  secant_sign={k:signs([r[k] for r in steps]) for k in ("GA_secant","P_secant","W_secant","WJ_secant","n_secant")},
  secant_range={k:[min(r[k] for r in steps), max(r[k] for r in steps)] for k in ("GA_secant","P_secant","W_secant","WJ_secant","n_secant")},rows=rr,secants=steps)
def main():
 gate0=read("gate08895","matched_signed_08895.json")
 assert gate0["ready"] and abs(gate0["anchor_time"]-T0)<1e-13
 ref=gate0["summary"]["N448-spatial"]
 gates=[read("gate"+str(int(round(t*100000))).zfill(5),"matched_local_signed_"+str(int(round(t*100000))).zfill(5)+".json") for t in TIMES]
 outputs={}; lineage={}
 for tag in TAGS:
  seq=[];prior=ref;receipts=[]
  for t,g in zip(TIMES,gates):
   assert g["ready"] and abs(g["anchor_time"]-t)<1e-13
   s=g["summary"][tag];r=g["rows"][tag]
   assert s["source_sha"]==prior["terminal_sha"] and len(r)==s["steps"]+1
   assert abs(r[0]["t"]-prior["last"]["t"])<1e-13 and abs(r[-1]["t"]-t)<1e-13
   for k in ("E","Z","A","B","P","P2","JE","M_history_sampled_lower"):
    close(r[0][k],prior["last"][k])
   seq+=r if not seq else r[1:]
   receipts.append(dict(source_sha=s["source_sha"],terminal_sha=s["terminal_sha"],steps=s["steps"],N=s["n"],dt=s["dt"],end=t))
   prior=s
  assert abs(seq[0]["t"]-T0)<1e-13 and abs(seq[-1]["t"]-T1)<1e-13
  outputs[tag]=ledger(seq);lineage[tag]=receipts
 result=dict(scope="Exact AC identity and actual native sampled weighted ledger increments on one continuous local history from common accepted .08895 anchor, three own control histories separately. No reset of original Z0 or historical M. Earlier signed n/j prefix incompletely observed; not assumed zero. No continuum quadrature certification, no instantaneous derivative from secants, no R3 or GR claim.",nu=NU,initial_Z0=Z0,initial_E0=E0,kappa=KAPPA,prefix="unknown preceding fully signed integral 0→.08895; exact historical record lower is inherited",lineage=lineage,outputs=outputs)
 Path("extreme_weighted_log_record_local_08925.json").write_text(json.dumps(result,indent=2,allow_nan=False))
 print("WEIGHTED_LOCAL_RECORD_SUMMARY",json.dumps(dict(result,outputs={k:{a:b for a,b in v.items() if a not in ("rows","secants")} for k,v in outputs.items()}),allow_nan=False),flush=True)
if __name__=="__main__":main()
