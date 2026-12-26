"""Read-only mixed/gradient Bessel caps on actual saved compact Galerkin states.
Uses native N0 from prior direct checkpoint tangent and N1 from logged native rows.
No full generated-mode N norm claim, no FFT/evolution repetition.
"""
import argparse,json,math
from pathlib import Path
import numpy as np
import compact_evolve as C
p=argparse.ArgumentParser();p.add_argument("--root",required=True);p.add_argument("--ortho",required=True);p.add_argument("--work",default="mapped");a=p.parse_args()
root=Path(a.root);terminal=json.loads(next(root.rglob("terminal.json")).read_text());o=json.loads(next(Path(a.ortho).rglob("ortho_spectral_remainder.json")).read_text())
rows=[];g=None
for f in sorted(root.rglob("state_*.npz")):
 meta=json.loads(f.with_suffix(".json").read_text());assert C.sha(f)==meta["checkpoint_sha256"]
 with np.load(f) as z:t=float(z["t"]);n=int(z["n"])
 row=next(x for x in terminal["rows"] if abs(x["t"]-t)<1e-12);direct=next(x for x in o["direct_checks"] if abs(x["t"]-t)<1e-12)
 assert direct["archive_sha"]==meta["checkpoint_sha256"] and direct["status"]=="success"
 if g is None:
  g=C.Compact(n,a.work,1);u=g.vector("u")
 assert g.n==n;g.load(f,u)
 U,Z,A,B=(2*row["E"],row["Z"],row["A"],row["B"]);theta=Z/A;m=A/Z;V=row["V"];P=row["P"];GA=row["P2"];N0sq=direct["native_N_norm2"];N1sq=row["f_native2"]
 M=np.zeros(5);raw=np.zeros(4)
 for sl in g.chunks():
  k=g.q[sl];w=np.sum(abs(u[:,sl])**2,axis=0)*g.weight[sl];wk=w/(1+theta*k)
  for j in range(5):M[j]+=float(np.sum(wk*k**j))
  for j in range(4):raw[j]+=float(np.sum(w*k**j))
 assert np.allclose(raw,[U,Z,A,B],rtol=1e-10,atol=1e-10)
 err=M[:-1]+theta*M[1:]-raw
 assert np.max(abs(err)/(1+raw))<1e-10
 D=M[0]*M[2]-M[1]**2;F=M[0]*M[3]-M[1]*M[2];assert D>0
 ell=F/D;R=M[4]-M[2]**2/M[0]-F*F/(M[0]*D);assert R>=-1e-8*max(1.,M[4])
 ng=N1sq-P*P/Z;nm=N0sq+theta*N1sq-P*P*M[0]/D;assert min(ng,nm)>=-1e-8*max(1.,N1sq)
 rg=math.sqrt(max(0.,V/A*ng));rm=math.sqrt(max(0.,R*nm))/A
 bg=P/Z+rg;bm=ell*P/A+rm;bgm=-P/Z+rg;bmm=-ell*P/A+rm
 assert GA/A<=min(bg,bm)+1e-8*max(1.,abs(GA/A)) and -GA/A<=min(bgm,bmm)+1e-8*max(1.,abs(GA/A))
 rowout=dict(t=t,n=n,source_sha=meta["checkpoint_sha256"],theta=theta,M=M.tolist(),D=D,F=F,R=R,ell=ell,premium=ell/m,P=P,GA_over_A=GA/A,N0_native_sq=N0sq,N1_native_sq=N1sq,gradient_residual=rg,mixed_residual=rm,gradient_upper=bg,mixed_upper=bm,minimum_upper=min(bg,bm),gradient_negative_upper=bgm,mixed_negative_upper=bmm,strict_mixed_improvement=bool(bm<bg),crossover_gap=rg-rm-(ell/m-1)*P/Z,max_recurrence_relative_error=float(np.max(abs(err)/(1+raw))))
 rows.append(rowout);print("EXTREME_MIXED_POINT",json.dumps(rowout),flush=True)
out=dict(scope="Native Galerkin numerical actual saved Fourier states; native N norm, no full generated-mode norm or continuum certificate",n=terminal["n"],dt=terminal["dt"],rows=rows)
Path("extreme_mixed_saved_audit.json").write_text(json.dumps(out,indent=2));print("EXTREME_MIXED_SAVED_SUMMARY",json.dumps(out),flush=True)
