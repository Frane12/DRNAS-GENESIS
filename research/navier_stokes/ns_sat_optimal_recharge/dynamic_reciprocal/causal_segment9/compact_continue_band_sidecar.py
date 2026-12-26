"""Original unchanged compact RK4 + accepted-step native integer band sidecar.
Scalar original diag is not modified; array diagnostics held separately. No extra FFT.
Histograms 0..1024 are exact mode unions and 1025 contains ALL higher modes.
"""
import argparse,json,math
from pathlib import Path
import numpy as np
import compact_continue_relative_clock as RC
C=RC.C;orig=C.Compact.diag;CAP=1024;BINS=CAP+2;record=[]
def diag(self,u,du,st=None):
 d=orig(self,u,du,st)
 bins=np.zeros((5,BINS),np.float64)
 for sl in self.chunks():
  q=self.q[sl];w=self.weight[sl];x=u[:,sl];N=du[:,sl]+C.NU*q*x
  k=np.minimum(q,CAP+1).astype(np.int64)
  E=w*np.sum(abs(x)**2,axis=0);T=w*np.sum((x.conj()*N).real,axis=0)
  for i,z in enumerate((E,q*E,T,np.maximum(T,0.),np.maximum(-T,0.))):bins[i]+=np.bincount(k,weights=z,minlength=BINS)
 assert np.isfinite(bins).all()
 totals=bins.sum(axis=1);assert abs(totals[0]-2*d["E"])<2e-8*max(1.,2*d["E"]);assert abs(totals[1]-d["Z"])<2e-8*max(1.,d["Z"])
 assert abs(totals[2])<2e-8*max(1.,abs(d["P"]));assert abs(totals[2]-(totals[3]-totals[4]))<1e-8*max(1.,totals[3],totals[4])
 record.append(dict(E=d["E"],Z=d["Z"],A=d["A"],bins=bins.tolist()))
 return d
C.Compact.diag=diag
def main():
 p=argparse.ArgumentParser()
 p.add_argument("--anchor",required=True);p.add_argument("--anchor-sha")
 p.add_argument("--out",required=True);p.add_argument("--work",required=True);p.add_argument("--n",type=int,required=True)
 p.add_argument("--dt",type=float,required=True);p.add_argument("--duration",type=float,required=True)
 p.add_argument("--every",type=int,required=True);p.add_argument("--diag-every",type=int,required=True)
 p.add_argument("--gate",type=float,default=5e-5);p.add_argument("--cfl",type=float,default=.2)
 p.add_argument("--workers",type=int,default=1);p.add_argument("--wall-minutes",type=float,default=165)
 a=p.parse_args();assert a.diag_every==1
 meta=json.loads(Path(a.anchor).with_suffix(".json").read_text());M=float(meta["row"]["M_history_sampled_lower"]);M0=1348.250064
 C.run(a)
 term=json.loads((Path(a.out)/"terminal.json").read_text());rows=term.get("rows",[])
 assert len(rows)<=len(record)
 for r,d in zip(rows,record):
  for k in ("E","Z","A"):assert abs(r[k]-d[k])<1e-10*max(1.,abs(r[k]))
  M=max(M,r["Z"]);d.update(t=r["t"],step=r["step"],M_history_sampled_lower=M,M0=M0,L_sampled=math.log(M/M0),K_sampled_upper=2*r["E"]*r["A"]/M**2)
 out=dict(scope="Native retained Fourier modal integer shell sums on every actual accepted step; no additional FFT, no PDE change. Original 0..1024 bins plus exact >1024 union. C unknown and sampled M only. Any rejected diagnostic not included.",anchor_sha=term.get("anchor_sha256"),accepted_steps=term.get("accepted_steps"),reason=term.get("reason"),bin_definition=["U","Z","signed_N_u","positive_modal_N_u","negative_modal_N_u_magnitude"],overflow_bin=1025,rows=record[:len(rows)])
 (Path(a.out)/"native_band_sidecar.json").write_text(json.dumps(out,separators=(",",":")));print("NATIVE_BAND_SIDECAR",dict(accepted=term.get("accepted_steps"),rows=len(rows),actual_diag=len(record),reason=term.get("reason")),flush=True)
if __name__=="__main__":main()
