"""Fixed-band normalized energy migration from actual native saved fields.
For fixed high set lambda>=R, F=U_H/U:
 F'=2<N,u_H>/U - 2nu(Z_H/U-cF).
Diffusive term nonnegative (high conditional mean >= full mean).
Hence flux integral >= (F_b-F_a)/2, regardless of record.
No C owner, no continuum certification from numerical rows.
"""
import json,math,hashlib,argparse
from pathlib import Path
import numpy as np
def read(p,n):return json.loads(next(Path(p).rglob(n)).read_text())
def sha(p):
 with open(p,"rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def stats(w,q,R):
 U=float(np.sum(w));Z=float(np.sum(w*q));A=float(np.sum(w*q*q));high=q>=R;UH=float(np.sum(w[high]));ZH=float(np.sum(w[high]*q[high]));c=Z/U;F=UH/U
 D=ZH/U-c*F;assert D>=-1e-10
 return dict(U=U,Z=Z,A=A,c=c,R=R,F=F,ZH_over_U=ZH/U,viscous_covariance=D)
def triple():
 from triple_root_center_nemesis import Solver,NU
 u=Solver(48).u;v=np.fft.fftfreq(48,1/48).astype(int);q=sum(x*x for x in np.meshgrid(v,v,v,indexing="ij",sparse=True));fields=[np.sum(abs(u)**2,axis=0)];raw=[];source=[];prev=None;tag="N48-spatial"
 for i in range(1,6):
  root=Path("gate"+str(i));j=json.loads(next(root.rglob("*.json")).read_text());rr=j["data"][tag]["rows"];m=j["summary"][tag]
  if prev is not None:assert prev==m["source_sha"]
  prev=m["terminal_sha"];f=next(Path("field"+str(i)).rglob("*terminal.npz"));assert sha(f)==prev
  with np.load(f) as z:
   assert float(z["t"])==i and int(z["n"])==48
   u=z["u"];fields.append(np.sum(abs(u)**2,axis=0))
  source.append(prev);raw.extend(rr if i==1 else rr[1:])
 assert len(raw)==2501 and all(b["t"]>a["t"] for a,b in zip(raw,raw[1:]))
 ends=[stats(w,q,0) for w in fields]
 M=0.
 for x in raw:
  M=max(M,x["Z"]);x["whole_M_sampled"]=M
 result=[]
 for a in range(5):
  for b in range(a+1,6):
   R=ends[b]["c"]/2;sa=stats(fields[a],q,R);sb=stats(fields[b],q,R);delta=sb["F"]-sa["F"]
   rr=[x for x in raw if x["t"]>=a-1e-12 and x["t"]<=b+1e-12];assert abs(rr[0]["t"]-a)<1e-12 and abs(rr[-1]["t"]-b)<1e-12
   M=rr[-1]["whole_M_sampled"];K=sb["U"]*sb["A"]/M**2;ratio=sb["c"]/sa["c"];record=abs(sb["Z"]-M)<=1e-10
   # Only exact shell-unions, no within-shell interpolation.
   bins=[(0,1),(1,4),(4,16),(16,64),(64,256),(256,int(q.max()))];sets=[]
   for lo,hi in bins:
    vals=np.unique(q[(q>lo)&(q<=hi)])
    if len(vals)==0:sets.append(False);continue
    ix=vals>=R;sets.append(True if np.all(ix) else False if not np.any(ix) else None)
   flux=None;visc_cost_proxy=None
   if None not in sets and all("shell_signed" in x for x in rr):
    f=[sum(y[0] for keep,y in zip(sets,x["shell_signed"]) if keep)/x["U"] for x in rr]
    flux=sum((y["t"]-x["t"])*(p+z)/2 for x,y,p,z in zip(rr,rr[1:],f,f[1:]));visc_cost_proxy=flux-delta/2
   result.append(dict(a=a,b=b,left=sa,right=sb,ratio=ratio,sampled_Kstar=K,sampled_endpoint_record=record,threshold_ratio=32*K,threshold_passes_sampled=record and ratio>=32*K,deltaF=delta,endpoint_flux_lower=delta/2,actual_shell_union=sets,sampled_signed_flux=flux,viscous_covariance_integral_from_balance_proxy=visc_cost_proxy,endpoint_identity_scope="numeric endpoint moments, exact formula"))
 return dict(scope="Torus Galerkin actual N48 t0→5, exact spectral sets and signed dense nonlinear transfer with trapezoid time quadrature. Actual continuous M unknown; no forced gate or C ownership.",source_sha=source,ends=ends,intervals=result)
def extreme():
 import compact_evolve as C
 p=Path("extreme");j=read("extgate","matched_signed_08705.json");m=j["summary"]["N384-primary"];paths=[next(p.rglob("state_000000.npz")),next(p.rglob("state_000005.npz"))]
 assert [sha(x) for x in paths]==[m["snapshots"][0]["sha"],m["terminal_sha"]]
 R=(m["last"]["Z"]/(2*m["last"]["E"]))/2;g=C.Compact(384,"tail_work",1);u=g.vector("u")
 rr=[]
 for i,p in enumerate(paths):
  g.load(p,u);U=Z=A=UH=ZH=0.
  for sl in g.chunks():
   q=g.q[sl];w=g.weight[sl]*np.sum(abs(u[:,sl])**2,axis=0);h=q>=R
   U+=float(np.sum(w));Z+=float(np.sum(w*q));A+=float(np.sum(w*q*q));UH+=float(np.sum(w[h]));ZH+=float(np.sum(w[h]*q[h]))
  c=Z/U;F=UH/U;D=ZH/U-c*F;assert D>=0
  z=[m["first"],m["last"]][i];assert max(abs(x-y)/max(1.,abs(y)) for x,y in zip([U,Z,A],[2*z["E"],z["Z"],z["A"]]))<1e-8
  rr.append(dict(t=z["t"],sha=sha(p),U=U,Z=Z,A=A,c=c,F=F,ZH_over_U=ZH/U,viscous_covariance=D))
 C.drop(u,flush=True)
 a,b=rr;delta=b["F"]-a["F"];K=b["U"]*b["A"]/m["last"]["M_history_sampled_lower"]**2;ratio=b["c"]/a["c"];E0=50.005008;Z0=1348.250064;c0=Z0/(2*E0)
 return dict(scope="Actual matched native N384 same-lineage two Fourier checkpoints only, fixed spectral set, no signed flux quadrature at unsaved intermediate modes, no actual C; sampled K only.",R=R,left=a,right=b,deltaF=delta,endpoint_flux_lower=delta/2,ratio=ratio,sampled_Kstar=K,threshold_ratio=32*K,threshold_passes_sampled=ratio>=32*K,original_c0=c0,original_c_ratio=b["c"]/c0,original_F_R_Markov_upper=min(1.,c0/R),original_F_R_not_directly_reconstructed=True)
if __name__=="__main__":
 p=argparse.ArgumentParser();p.add_argument("--task",choices=["triple","extreme"],required=True);a=p.parse_args();r=triple() if a.task=="triple" else extreme();Path("high_tail_"+a.task+".json").write_text(json.dumps(r,indent=2));print("HIGH_TAIL_MIGRATION_"+a.task.upper(),json.dumps(r),flush=True)
