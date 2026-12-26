"""Actual finite-window Duhamel signed band ledger, no trajectory rerun.
I_k = u_b - exp(-nu lambda h)u_a exactly from two saved numerical endpoints.
No assumption on unobserved temporal N. The heat, interference and norm
terms exactly recover endpoint high-band energy difference.
"""
import json,math
from pathlib import Path
import numpy as np
import compact_evolve as C
NU=1e-8
j=json.loads(next(Path("gate").rglob("matched_signed_08705.json")).read_text());m=j["summary"]["N384-primary"];p=Path("parent")
fa=next(p.rglob("state_000000.npz"));fb=next(p.rglob("state_000005.npz"))
assert [C.sha(fa),C.sha(fb)]==[m["snapshots"][0]["sha"],m["terminal_sha"]]
a,b=m["first"],m["last"];h=b["t"]-a["t"];assert h>0
g=C.Compact(384,"band_work",1);budget=g.budget();print("PREFLIGHT",budget,flush=True)
if not budget["allowed"]:raise RuntimeError("resource guard")
ua=g.vector("ua");ub=g.vector("ub");du=g.vector("du");g.load(fa,ua);g.load(fb,ub)
Ua,Ub=2*a["E"],2*b["E"];ca,cb=a["Z"]/Ua,b["Z"]/Ub;ma,mb=a["A"]/a["Z"],b["A"]/b["Z"]
thresholds=sorted(set([ca/2,cb/2,ca,cb,ma,mb]));rec={R:dict(Ua=0.,Ub=0.,Za=0.,Zb=0.,thermal=0.,interference=0.,I_squared=0.,T_a=0.,T_b=0.,T_a_pos=0.,T_a_neg=0.,T_b_pos=0.,T_b_neg=0.) for R in thresholds};global_rec=dict(Ua=0.,Ub=0.,Za=0.,Zb=0.,T_a=0.,T_b=0.)
for sl in g.chunks():
 q=g.q[sl];w=g.weight[sl];x=ua[:,sl];y=ub[:,sl];heat=np.exp(-NU*q*h);H=heat*x;I=y-H
 E0=w*np.sum(abs(x)**2,axis=0);E1=w*np.sum(abs(y)**2,axis=0);th=E0*(heat*heat-1);J=2*w*np.sum((H.conj()*I).real,axis=0);S=w*np.sum(abs(I)**2,axis=0)
 assert np.max(abs(E1-E0-th-J-S))<1e-9
 for k,v in (("Ua",E0),("Ub",E1),("Za",E0*q),("Zb",E1*q)):global_rec[k]+=float(np.sum(v))
 for R,L in rec.items():
  bmask=q>=R
  for k,v in (("Ua",E0),("Ub",E1),("Za",E0*q),("Zb",E1*q),("thermal",th),("interference",J),("I_squared",S)):L[k]+=float(np.sum(v[bmask]))
for lab,u in (("a",ua),("b",ub)):
 g.rhs_into(u,du)
 for sl in g.chunks():
  q=g.q[sl];w=g.weight[sl];x=u[:,sl];N=du[:,sl]+NU*q*x;T=w*np.sum((x.conj()*N).real,axis=0)
  global_rec["T_"+lab]+=float(np.sum(T))
  for R,L in rec.items():
   t=T[q>=R];L["T_"+lab]+=float(np.sum(t));L["T_"+lab+"_pos"]+=float(np.sum(np.maximum(t,0.)));L["T_"+lab+"_neg"]+=float(np.sum(np.maximum(-t,0.)))
for k,v in (("Ua",Ua),("Ub",Ub),("Za",a["Z"]),("Zb",b["Z"])):assert abs(global_rec[k]-v)<1e-8*max(1.,abs(v))
assert abs(global_rec["T_a"])<1e-7*abs(a["P"]) and abs(global_rec["T_b"])<1e-7*abs(b["P"])
for R,L in rec.items():
 F0=L["Ua"]/Ua;F1=L["Ub"]/Ub;norm=L["Ua"]*(1/Ub-1/Ua);thermal=L["thermal"]/Ub;inter=L["interference"]/Ub;pos=L["I_squared"]/Ub
 assert abs(F1-F0-thermal-inter-pos-norm)<1e-10
 cov0=L["Za"]/Ua-ca*F0;cov1=L["Zb"]/Ub-cb*F1;Ta=L["T_a"]/Ua;Tb=L["T_b"]/Ub
 assert min(cov0,cov1)>=-1e-9
 L.update(Fa=F0,Fb=F1,deltaF=F1-F0,heat_loss_normalized=thermal,nonlinear_interference_normalized=inter,nonlinear_square_normalized=pos,global_energy_normalization=norm,exact_endpoint_reconstruction_error=F1-F0-thermal-inter-pos-norm,covariance_a=cov0,covariance_b=cov1,signed_flux_a=Ta,signed_flux_b=Tb,Fprime_a=2*Ta-2*NU*cov0,Fprime_b=2*Tb-2*NU*cov1,endpoint_flux_trapezoid=h*(Ta+Tb)/2,endpoint_viscous_cost_trapezoid=h*NU*(cov0+cov1)/2,endpoint_trapezoid_identity_defect=h*(Ta+Tb)/2-h*NU*(cov0+cov1)/2-(F1-F0)/2,exact_flux_integral_lower=(F1-F0)/2)
moving={}
for name,Ra,Rb in (("c/2",ca/2,cb/2),("c",ca,cb),("m",ma,mb)):
 A=rec[Ra];B=rec[Rb];jump=B["Fb"]-A["Fb"];direct=B["Fb"]-A["Fa"];assert abs(direct-A["deltaF"]-jump)<1e-12
 moving[name]=dict(Ra=Ra,Rb=Rb,frozen_left_change=A["deltaF"],boundary_at_b=jump,total_change=direct,alternate_left_boundary=B["Fa"]-A["Fa"],alternate_frozen_right=B["deltaF"],signed_window_identity_error=direct-A["deltaF"]-jump)
out=dict(scope="Exact finite-window Duhamel endpoint decomposition on actual native retained modes; floating checks, native endpoint N flux, endpoint-only trapezoid not continuous certificate. Moving mask signed transfer exact at available endpoints, never counted as viscosity. No actual C.",a=a["t"],b=b["t"],sha=[C.sha(fa),C.sha(fb)],global_rec=global_rec,thresholds=rec,moving=moving)
Path("extreme_band_duhamel.json").write_text(json.dumps(out,indent=2));print("EXTREME_BAND_DUHAMEL",json.dumps(out),flush=True)
