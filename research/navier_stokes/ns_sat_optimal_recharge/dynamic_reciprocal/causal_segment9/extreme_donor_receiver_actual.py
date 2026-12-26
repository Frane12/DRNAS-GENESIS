"""Actual native 4-band donor/receiver ledger. Low-low direct exact-support FFT;
high edges recovered from full native signed band net totals and antisymmetry.
No added trajectory or full-grid RHS recomputation.
"""
import json,math
from pathlib import Path
import numpy as np
from scipy import fft
import compact_evolve as C
d=json.loads(next(Path("duhamel").rglob("extreme_band_duhamel.json")).read_text())
R=[d["moving"][k]["Rb"] for k in ("c/2","c","m")];assert 0<R[0]<R[1]<R[2]
p=Path("parent");paths=[next(p.rglob("state_000000.npz")),next(p.rglob("state_000005.npz"))]
assert [C.sha(f) for f in paths]==d["sha"]
g=C.Compact(384,"edges_work",1);u=g.vector("u")
N=96;assert 3*math.sqrt(R[-1])<N/2
K=np.fft.fftfreq(N,1/N).astype(int);Kz=np.arange(N//2+1);k=np.meshgrid(K,K,Kz,indexing="ij",sparse=True);q=sum(x*x for x in k)
def inv(x):return fft.irfftn(x,s=(N,)*3,axes=(-3,-2,-1),norm="forward",workers=1)
def field(which):
 full=np.zeros((3,N,N,N//2+1),complex)
 for sl in g.chunks():
  keep=g.q[sl]<=4*R[-1];ks=g.k[:,sl][:,keep].astype(int)
  full[:,ks[0]%N,ks[1]%N,ks[2]]=which[:,sl][:,keep]
 return full
def run(t,f,lab):
 g.load(f,u);uh=field(u);full=inv(uh);U=d["global_rec"]["U"+lab];Q=q
 bands=[Q<R[0],(Q>=R[0])&(Q<R[1]),(Q>=R[1])&(Q<R[2])]
 donor=[uh*mask for mask in bands];v=[inv(x) for x in donor];raw=np.zeros((3,3))
 # Low donor and receiver frequencies imply |advector|<2sqrt(R_m) exactly;
 # full actual possible advector support included, beyond it no contributing triad.
 for j in range(3):
  adv=np.zeros_like(full)
  for l in range(3):adv+=full[l]*inv(1j*k[l]*donor[j])
  for i in range(3):raw[i,j]=-float(np.mean(np.sum(v[i]*adv,axis=0)))/U
 anti=float(np.max(abs(raw+raw.T)));assert anti<1e-8
 low=(raw-raw.T)/2
 ttot=d["global_rec"]["T_"+lab]/U
 qtail=[d["thresholds"][str(r)]["T_"+lab]/U for r in R]
 native=np.array([ttot-qtail[0],qtail[0]-qtail[1],qtail[1]-qtail[2],qtail[2]])
 mat=np.zeros((4,4));mat[:3,:3]=low
 for i in range(3):mat[i,3]=native[i]-np.sum(low[i]);mat[3,i]=-mat[i,3]
 assert np.max(abs(mat+mat.T))==0. and np.max(abs(mat.sum(axis=1)-native))<1e-8
 # Native actual kinetic band energies, not inferred from transfers.
 eglob=d["global_rec"]["U"+lab];tails=[d["thresholds"][str(r)]["U"+lab] for r in R]
 energies=np.array([eglob-tails[0],tails[0]-tails[1],tails[1]-tails[2],tails[2]])
 return dict(t=t,sha=C.sha(f),U=U,thresholds=R,band_energy=energies.tolist(),band_fraction=(energies/U).tolist(),raw_direct_low_3x3=raw.tolist(),raw_low_antisymmetry_error=anti,antisymmetrized_low_max_change=float(np.max(abs(low-raw))),native_band_net=native.tolist(),donor_receiver_rows=mat.tolist(),high_edge_construction="row closure from actual native full Galerkin band transfer plus exact antisymmetry, not a separately integrated FFT",row_residual=(mat.sum(axis=1)-native).tolist(),max_row_residual=float(np.max(abs(mat.sum(axis=1)-native))))
a,b=[run(d[k],f,k) for k,f in zip(("a","b"),paths)]
# Edge endpoint trapezoid is merely numerical approximation; no false continuous transfer certificate.
h=b["t"]-a["t"];integ=h*(np.array(a["donor_receiver_rows"])+np.array(b["donor_receiver_rows"]))/2
out=dict(scope="Exact finite Galerkin donor/receiver antisymmetry, direct 3x3 low edges using all possible full advector modes by frequency support, high edges uniquely reconstructed from native full nonlinear band row sums; actual saved endpoint data floating. Endpoint trapezoid only, no continuum C ownership or omitted modes.",left=a,right=b,edge_endpoint_trapezoid=integ.tolist())
Path("extreme_donor_receiver.json").write_text(json.dumps(out,indent=2));print("EXTREME_DONOR_RECEIVER",json.dumps(out),flush=True)
