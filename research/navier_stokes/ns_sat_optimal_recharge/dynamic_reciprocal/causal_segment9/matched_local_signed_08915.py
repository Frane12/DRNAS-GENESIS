"""Matched local continuation .08905 -> .08915 from all three distinct own anchors, not independent t0."""
import json,math,os
from pathlib import Path
import numpy as np
import compact_evolve as C
from choose_anchor import field_compare
from ortho_compact_remainder_audit import ortho
NU=1e-8;E0=50.005008;Z0=1348.250064
T0=.08905;T1=.08915
EXPECTED={"N448-primary":[448,5,0.00002,"9340a08c0df3d5c2d8a2436c499d9316e2631b8207065068739cc6d7e5f4be23"],"N448-local-half":[448,10,0.00001,"941f33ee49c7d2aa5dc5c3daa0b9f74bcd7185e7310a8c51820c3b8e89137dc7"],"N512-local-spatial":[512,10,0.00001,"16c4e0aad0cc73c6cdecd3910362e846adf57daf41e370668eecbf381e2a7006"]}
def map_compare(small,big):
 with np.load(small) as z: ns=int(z['n'])
 with np.load(big) as z: nb=int(z['n'])
 assert ns==448 and nb==512
 gs=C.Compact(ns,"compare_small",1);gb=C.Compact(nb,"compare_big",1);us=gs.vector("u");ub=gb.vector("u");gs.load(small,us);gb.load(big,ub)
 K=gb.cut;offset={};j=0
 for x in range(-K,K+1):
  ymax=math.isqrt(K*K-x*x)
  for y in range(-ymax,ymax+1):
   offset[(x,y)]=j;j+=math.isqrt(K*K-x*x-y*y)+1
 assert j==gb.size
 err=ref=extra=0.;maximum=0.;j=0;K=gs.cut
 for x in range(-K,K+1):
  ymax=math.isqrt(K*K-x*x)
  for y in range(-ymax,ymax+1):
   r=math.isqrt(K*K-x*x-y*y)+1;k=offset[(x,y)];sl=slice(j,j+r)
   a=us[:,sl];b=ub[:,k:k+r];w=gs.weight[sl]*gs.q[sl]**2;df=a-b
   err+=float(np.sum(abs(df)**2*w));ref+=float(np.sum(abs(a)**2*w));maximum=max(maximum,float(np.max(abs(df),initial=0)));j+=r
 assert j==gs.size
 for sl in gb.chunks():
  mask=gb.q[sl]>gs.cut**2;v=ub[:,sl];w=gb.weight[sl]*gb.q[sl]**2
  extra+=float(np.sum(abs(v[:,mask])**2*w[mask]))
 C.drop(us,flush=True);C.drop(ub,flush=True)
 return dict(homogeneous_H2_field_relative=math.sqrt((err+extra)/max(ref,1e-300)),common_H2_relative=math.sqrt(err/max(ref,1e-300)),extra_spatial_H2_relative=math.sqrt(extra/max(ref,1e-300)),max_common_complex_difference=maximum)
def rel(a,b):return abs(a-b)/max(1e-30,abs(a),abs(b))
def close(a,b,tol=2e-8):assert rel(a,b)<=tol,(a,b,rel(a,b))
def trap(rows,k):return sum((z["t"]-a["t"])*(a[k]+z[k])/2 for a,z in zip(rows,rows[1:]))
def direct(file,row,tag):
 with np.load(file) as z: n=int(z["n"])
 g=C.Compact(n,"moment_"+tag,1);u=g.vector("u");g.load(file,u)
 moms=[0.]*5
 for sl in g.chunks():
  k=g.q[sl];w=g.weight[sl]*np.sum(abs(u[:,sl])**2,axis=0)
  for j in range(5):moms[j]+=float(np.sum(w*k**j))
 for a,b in zip(moms,[2*row["E"],row["Z"],row["A"],row["B"],row["C4_algebraic"]]):close(a,b)
 C.drop(u,flush=True);del u
 for f in Path("moment_"+tag).glob("*.bin"):f.unlink()
 return dict(U=moms[0],Z=moms[1],A=moms[2],B=moms[3],C4=moms[4],max_relative=max(rel(a,b) for a,b in zip(moms,[2*row["E"],row["Z"],row["A"],row["B"],row["C4_algebraic"]])))
def main():
 data={};rows_by={};summary={}
 for tag,(n,steps,h,source) in EXPECTED.items():
  root=Path("parents")/tag;term=json.loads(next(root.rglob("terminal.json")).read_text());raw=term["rows"]
  assert term["reason"]=="target" and term["anchor_sha256"]==source and term["accepted_steps"]==steps and term["n"]==n and abs(term["time"]-T1)<1e-13 and abs(term["anchor_time"]-T0)<1e-13
  assert len(term["accepted_h"])==steps and all(abs(x-h)<1e-14 for x in term["accepted_h"])
  assert len(raw)==steps+1 and [x["step"] for x in raw]==list(range(steps+1))
  assert all(abs(x["t"]-(T0+i*h))<1e-13 for i,x in enumerate(raw))
  side=json.loads(next(root.rglob("native_band_sidecar.json")).read_text())
  assert side["reason"]=="target" and side["anchor_sha"]==source and side["accepted_steps"]==steps
  assert len(side["rows"])==len(raw) and side["overflow_bin"]==1025
  for x,y in zip(raw,side["rows"]):
   assert x["step"]==y["step"] and abs(x["t"]-y["t"])<1e-13
   bins=np.asarray(y["bins"]);assert bins.shape==(5,1026) and np.isfinite(bins).all()
   ts=bins.sum(axis=1);close(ts[0],2*x["E"]);close(ts[1],x["Z"])
   assert abs(ts[2])<2e-8*max(1.,abs(x["P"])) and abs(ts[2]-(ts[3]-ts[4]))<1e-8*max(1.,ts[3],ts[4])
   close(y["M_history_sampled_lower"],x["M_history_sampled_lower"])
   assert x["tail"]<=.00005 and x["max_accepted_stage_CFL"]<=.2 and x["max_accepted_stage_tail"]<=.00005
  snapshots=[]
  for file in sorted(root.rglob("state_*.npz")):
   meta=json.loads(file.with_suffix(".json").read_text());assert C.sha(file)==meta["checkpoint_sha256"] and meta["anchor_sha256"]==source
   step=meta["step"];assert abs(meta["row"]["t"]-raw[step]["t"])<1e-13
   snapshots.append(dict(step=step,t=raw[step]["t"],sha=meta["checkpoint_sha256"]))
  assert [x["step"] for x in snapshots]==term["snapshots"] and snapshots[-1]["step"]==steps
  file=next(root.rglob(f"state_{steps:06d}.npz"));data[tag]=file
  rows=[]
  for x in raw:
   o=ortho(x);assert o["status"]=="regular Delta";J=o["inner"];GA=o["GA"];ellP=o["ellP"];A=x["A"];X=o["X_sampled"]
   close(J,x["orthogonal_J"]);close(ellP,x["ellP"]);close(x["Gamma"],2*x["Gram"]*J)
   assert x["relative_r_defined"]==1 and x["relative_r_undefined_sentinel"]==0 and ellP>0
   close(x["relative_r"],-J/ellP);close(x["net"],x["C_N"]-x["nuV"]);close(x["mprime"],2*x["m"]*x["net"])
   close(x["JE"],x["AV"]+x["ZDelta2"]);close(x["JE_prime"],x["AV_prime"]+x["ZDelta2_prime"])
   K=2*x["E"]*A/x["M_history_sampled_lower"]**2
   gamma=x["c"]/x["m"];nsource=GA/A-NU*x["c"]*(3-gamma);jea=x["JE"]/A;cost=NU*jea
   close(nsource-cost,GA/A-x["nu_B_over_A_plus_c"]);close(jea,x["V"]+x["Delta"]**2/x["m"])
   Hratio=A/x["Z"]**3;Dlog=2*GA/A-6*x["P"]/x["Z"]-2*NU*(x["B"]/A-3*x["m"]);close(Hratio,x["H_ratio"]);close(Dlog,x["D_log_H"])
   pp=x["P"]/x["Z"];bb=x["B"]/A;lam=o["ell"]/x["m"];Q=A/x["Z"]**(5/3);lq=Dlog+4*x["Z_prime"]/(3*x["Z"]);rs=1-(5/3+NU*(bb-5*x["m"]/3)/pp)/lam if pp>0 else None
   assert rs is not None and abs(lq-2*lam*pp*(rs+x["orthogonal_J"]/ellP))<1e-8
   rows.append(dict(x,W=lq/x["Z"],W_J=lq/x["Z"]+2*NU*(jea-x["c"])/x["Z"],record_L_sampled=math.log(x["M_history_sampled_lower"]/Z0),record_Phi_sampled=max(0.,math.log(K)),record_n_full_gate=nsource*(K>1),record_j_full_gate=jea*(K>1),Q=Q,Qdot=Q*lq,log_Qprime=lq,rstar=rs,r_minus_rstar=-J/ellP-rs,n_source=nsource,gamma=gamma,JE_over_A=jea,AV_over_A=x["AV"]/A,ZDelta2_over_A=x["ZDelta2"]/A,nu_JE_over_A=cost,n_over_X=nsource/X,nu_JE_over_AX=cost/X,n_minus_cost=nsource-cost,C4_algebraic=o["C4_algebraic"],Rnorm2_algebraic=o["Rnorm2_algebraic"],J=J,GA=GA,ellP=ellP,r=-J/ellP,J_over_A=J/A,ellP_over_A=ellP/A,GA_over_A=GA/A,J_over_AX=J/(A*X),ellP_over_AX=ellP/(A*X),GA_over_AX=GA/(A*X),net_common_over_AX=(GA/A-x["nu_B_over_A_plus_c"])/X,K_sampled_upper=K,QJ_sampled_upper=o["QJ_sampled"],X_sampled=X))
  for x in rows:
   U=2*x["E"];Z=x["Z"];m=x["m"];delta=1-x["c"]/m;K=x["K_sampled_upper"]
   G=m*delta**2*K**2/U**2;bs=math.sqrt(Z)*m**.75*math.sqrt(delta)
   x.update(Ggeom_sampled=G,C_B_eta=x["P"]/(Z*bs),C_B_eta_nu=NU*m/bs,C_B_epsilon=(x["P"]/Z-NU*m)/bs,product_growth_log=2*(x["P"]/Z-NU*(m+x["c"])),h_net=x["H"]/Z**2,H_norm=x["H"]/(2*Z**2))
   close(x["Jprime"],4*Z*x["H_norm"]**2)
   close(x["h_net"],G**.25*x["C_B_epsilon"])
  for i,x in enumerate(rows):
   a=rows[max(0,i-1)];b=rows[min(len(rows)-1,i+1)];x["r_secant"]=(b["r"]-a["r"])/(b["t"]-a["t"]);x["r_secant_span"]=[a["t"],b["t"]]
   j=min(max(i,1),len(rows)-2);aa,bb,cc=rows[j-1:j+2];h1=bb["t"]-aa["t"];h2=cc["t"]-bb["t"]
   x["rsecond_finite_difference"]=2*((cc["r"]-bb["r"])/h2-(bb["r"]-aa["r"])/h1)/(h1+h2)
  keys=["J","Gamma","J_over_A","J_over_AX","ellP_over_AX","GA_over_AX","net","net_common_over_AX","AV_prime","ZDelta2_prime","JE_prime","nuV","n_source","n_over_X","JE_over_A","nu_JE_over_A","nu_JE_over_AX","n_minus_cost","D_log_H","log_Qprime","Qdot","record_n_full_gate","record_j_full_gate"]
  I={k:trap(rows,k) for k in keys}
  I["alpha_log_secant"]=math.log(rows[-1]["H"]/rows[0]["H"])/math.log(rows[-1]["Z"]/rows[0]["Z"]);I["log_H_endpoint"]=math.log(rows[-1]["H_ratio"]/rows[0]["H_ratio"]);I["log_Q_endpoint"]=math.log(rows[-1]["Q"]/rows[0]["Q"]);I["log_H_quadrature_gap"]=I["D_log_H"]-I["log_H_endpoint"];I["log_Q_quadrature_gap"]=I["log_Qprime"]-I["log_Q_endpoint"]
  I["record_full_gate_margin_proxy"]=rows[-1]["record_L_sampled"]-rows[0]["record_L_sampled"]-I["record_n_full_gate"];I["record_identity_rhs_proxy"]=(rows[0]["record_Phi_sampled"]-rows[-1]["record_Phi_sampled"])/2-NU*I["record_j_full_gate"];I["record_identity_quadrature_defect"]=I["record_full_gate_margin_proxy"]-I["record_identity_rhs_proxy"]
  I["signed_split_error"]=I["GA_over_AX"]-I["ellP_over_AX"]-I["J_over_AX"]
  I["net_log_m_error"]=I["net"]-.5*math.log(rows[-1]["m"]/rows[0]["m"])
  for key in ["AV","ZDelta2","JE"]:I[key+"_endpoint_change"]=rows[-1][key]-rows[0][key];I[key+"_quadrature_gap"]=I[key+"_prime"]-I[key+"_endpoint_change"]
  final_moments=direct(file,rows[-1],tag)
  sign={k:dict(positive=sum(x[k]>0 for x in rows),negative=sum(x[k]<0 for x in rows),zero=sum(x[k]==0 for x in rows)) for k in ["r_secant","rsecond_finite_difference","P","Gamma","J","ellP","GA","net","n_source","n_minus_cost","D_log_H","log_Qprime","Qdot","r_minus_rstar","AV_prime","ZDelta2_prime","JE_prime","net_common_over_AX"]}
  rows_by[tag]=rows
  summary[tag]=dict(n=n,steps=steps,dt=h,source_sha=source,terminal_sha=snapshots[-1]["sha"],snapshots=snapshots,first=rows[0],last=rows[-1],sign=sign,P_nonpositive=sum(x["P"]<=0 for x in rows),rsecond_numerical_range=[min(x["rsecond_finite_difference"] for x in rows),max(x["rsecond_finite_difference"] for x in rows)],integrals=I,direct_terminal_moments=final_moments,resource=term["resource"])
 a=data["N448-primary"];b=data["N448-local-half"];c=data["N512-local-spatial"];cmp1=field_compare(a,b,448);cmp2=map_compare(b,c)
 ready=max(cmp1["homogeneous_H2_field_relative"],cmp2["homogeneous_H2_field_relative"])<1e-6
 common={}
 for tag,idx in [("N448-local-half",2),("N512-local-spatial",2)]:
  primary=rows_by["N448-primary"];other=rows_by[tag][::idx];assert len(primary)==len(other)
  assert all(abs(a["t"]-b["t"])<1e-13 for a,b in zip(primary,other))
  ks=["E","Z","D","H","r","Gamma","J","ellP","GA","AV","ZDelta2","AV_prime","ZDelta2_prime","net","nuV","n_source","JE_over_A","nu_JE_over_A","n_minus_cost"]
  common[tag]=dict(maximum_relative={k:max(rel(a[k],b[k]) for a,b in zip(primary,other)) for k in ks},integral_difference={k:summary[tag]["integrals"][k]-summary["N448-primary"]["integrals"][k] for k in summary[tag]["integrals"]})
 ready=ready and max(common[k]["maximum_relative"][j] for k in common for j in ["E","Z","D","H"])<5e-7
 prior=json.loads(next(Path("gate").rglob("matched_local_signed_08905.json")).read_text());assert prior["ready"] and abs(prior["anchor_time"]-T0)<1e-13
 for tag,x in summary.items():
  assert prior["summary"][tag]["terminal_sha"]==x["source_sha"]
  for k in ("E","Z","A","B","P","P2","r","AV","ZDelta2","JE"):close(prior["summary"][tag]["last"][k],x["first"][k])
 out=dict(scope="Matched native Galerkin accepted-step diagnostics, exact algebraic signed identities evaluated floating, sampled M lower only, quadrature numerical, no full continuum certification; local lift from accepted actual highest-resolution N448 .08895 only, not independent t0 N512, original N384 .08905 remains rejected",ready=bool(ready),anchor_time=T1,summary=summary,common=common,primary_half=cmp1,primary_spatial=cmp2,rows=rows_by)
 Path("matched_local_signed_08915.json").write_text(json.dumps(out,indent=2));print("MATCHED_LOCAL_SIGNED_08915_SUMMARY",json.dumps({k:v for k,v in out.items() if k!="rows"}),flush=True)
 assert ready, "strict local remedy H² or moments gate failed; saved actual metrics"
if __name__=="__main__":main()
