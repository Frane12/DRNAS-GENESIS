"""Read-only accepted-step integer band sidecar reducer; no field interpolation.
Fixed and moving c/2,c,m four disjoint bands. Moving boundary is exact
endpoint stock transfer, never viscosity. Native signed transfer before abs.
"""
import json,argparse,math
from pathlib import Path
import numpy as np
NU=1e-8
p=argparse.ArgumentParser();p.add_argument("--root",required=True);a=p.parse_args()
root=Path(a.root);term=json.loads(next(root.rglob("terminal.json")).read_text());ledger=json.loads(next(root.rglob("native_band_sidecar.json")).read_text());assert term["anchor_sha256"]==ledger["anchor_sha"] and term["accepted_steps"]==ledger["accepted_steps"]
rows=term["rows"];ls=ledger["rows"];assert len(rows)==len(ls)==term["accepted_steps"]+1
def cuts(r):return [r["c"]/2,r["c"],r["m"]]
def bands(r,d,cut):
 assert 0<cut[0]<cut[1]<cut[2]<ledger["overflow_bin"]
 ix=[0]+[int(math.ceil(x)) for x in cut]+[ledger["overflow_bin"]+1];v=np.array(d["bins"])
 b=np.stack([v[:,i:j].sum(axis=1) for i,j in zip(ix,ix[1:])],axis=1)
 U=2*r["E"];Z=r["Z"];c=Z/U
 assert abs(b[0].sum()-U)<1e-7*U and abs(b[1].sum()-Z)<1e-7*Z and abs(b[2].sum())<1e-7*max(1.,abs(r["P"]))
 F=b[0]/U;T=b[2]/U;visc=-2*NU*b[1]/U;norm=2*NU*c*F
 return dict(cuts=cut,energy=b[0],Z=b[1],fraction=F,signed_transfer=T,positive_modal_transfer=b[3]/U,negative_modal_transfer_magnitude=b[4]/U,physical_viscous_rate=visc,normalization_rate=norm,net_fraction_rate=2*T+visc+norm)
def serialize(d):return {k:v.tolist() if isinstance(v,np.ndarray) else v for k,v in d.items()}
for r,d in zip(rows,ls):
 assert abs(r["t"]-d["t"])<1e-13 and r["step"]==d["step"] and all(abs(r[k]-d[k])<1e-8*max(1.,abs(r[k])) for k in ("E","Z","A"))
fixed=cuts(rows[-1]);out=[];windows=[]
tot={k:np.zeros(4) for k in ("fixed_source","fixed_visc","fixed_norm","moving_source","moving_visc","moving_norm","moving_boundary","fixed_positive_native_T","fixed_negative_native_T_magnitude")}
prevF=None;prevM=None
for i,(r,d) in enumerate(zip(rows,ls)):
 F=bands(r,d,fixed);M=bands(r,d,cuts(r));out.append(dict(t=r["t"],step=r["step"],M_sampled_lower=d["M_history_sampled_lower"],K_sampled_upper=d["K_sampled_upper"],fixed=serialize(F),moving=serialize(M)))
 if not i:prevF=F;prevM=M;continue
 dt=r["t"]-rows[i-1]["t"];MF=bands(r,d,prevM["cuts"]);boundary=M["fraction"]-MF["fraction"];assert abs(boundary.sum())<1e-12
 srcF=dt*(F["signed_transfer"]+prevF["signed_transfer"]);visF=dt*(F["physical_viscous_rate"]+prevF["physical_viscous_rate"])/2;normF=dt*(F["normalization_rate"]+prevF["normalization_rate"])/2
 srcM=dt*(MF["signed_transfer"]+prevM["signed_transfer"]);visM=dt*(MF["physical_viscous_rate"]+prevM["physical_viscous_rate"])/2;normM=dt*(MF["normalization_rate"]+prevM["normalization_rate"])/2
 deltaF=F["fraction"]-prevF["fraction"];deltaM=M["fraction"]-prevM["fraction"]
 vals=dict(fixed_source=srcF,fixed_visc=visF,fixed_norm=normF,moving_source=srcM,moving_visc=visM,moving_norm=normM,moving_boundary=boundary,fixed_positive_native_T=dt*(np.maximum(F["signed_transfer"],0)+np.maximum(prevF["signed_transfer"],0))/2,fixed_negative_native_T_magnitude=dt*(np.maximum(-F["signed_transfer"],0)+np.maximum(-prevF["signed_transfer"],0))/2)
 for k,v in vals.items():tot[k]+=v
 windows.append(dict(left=rows[i-1]["t"],right=r["t"],**serialize(vals),fixed_delta=deltaF.tolist(),moving_delta=deltaM.tolist(),fixed_residual=(deltaF-srcF-visF-normF).tolist(),moving_residual=(deltaM-srcM-visM-normM-boundary).tolist()))
 prevF=F;prevM=M
dF=np.array(out[-1]["fixed"]["fraction"])-np.array(out[0]["fixed"]["fraction"]);dM=np.array(out[-1]["moving"]["fraction"])-np.array(out[0]["moving"]["fraction"]);Fres=dF-tot["fixed_source"]-tot["fixed_visc"]-tot["fixed_norm"];Mres=dM-tot["moving_source"]-tot["moving_visc"]-tot["moving_norm"]-tot["moving_boundary"]
result=dict(scope="Every actual accepted native shell source, fixed and moving disjoint bands; signed source and viscosity/normalization quadrature numerical, boundary stock difference exact in discrete endpoint algebra. Band net alone does not identify individual donor/receiver edges. Original record M sampled lower only; actual C unknown.",anchor_sha=ledger["anchor_sha"],count=len(rows),fixed_cuts=fixed,totals=serialize(tot),fixed_delta=dF.tolist(),moving_delta=dM.tolist(),fixed_residual=Fres.tolist(),moving_residual=Mres.tolist(),first=out[0],last=out[-1],steps=windows,rows=out)
Path("native_band_sidecar_audit.json").write_text(json.dumps(result,indent=2));print("NATIVE_BAND_SIDECAR_AUDIT",json.dumps({k:v for k,v in result.items() if k not in ("rows","steps")}),flush=True)
