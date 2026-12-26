"""Actual native temporal donor/receiver triad derivatives on fixed shell bands.
Full projected NS tangent N_t and weighted commutator; exact identities floating.
"""
import argparse,json,hashlib,math
from pathlib import Path
import numpy as np
from scipy import fft
from triple_root_center_nemesis import Solver,NU,project
p=argparse.ArgumentParser();p.add_argument("--t",type=int,required=True);p.add_argument("--tag",required=True);p.add_argument("--sha",required=True);a=p.parse_args()
f=next(Path("parent").rglob("*terminal.npz"));hist=json.loads(next(Path("parent").rglob("*history.json")).read_text());row=hist["rows"][-1]
with open(f,"rb") as h:assert hashlib.file_digest(h,"sha256").hexdigest()==a.sha
with np.load(f) as z:
 n=int(z["n"]);u=z["u"].copy();assert float(z["t"])==a.t and float(z["nu"])==NU
g=Solver(n);assert np.max(abs(u[:,~g.mask]))==0.
# Full padded products, retained Leray projection only after complete multiplication.
N=2*n;k0=np.fft.fftfreq(n,1/n).astype(int);idx=k0%N
kv=np.fft.fftfreq(N,1/N).astype(int);k=np.meshgrid(kv,kv,kv,indexing="ij",sparse=True)
def embed(x):
 out=np.zeros((3,N,N,N),complex);out[:,idx[:,None,None],idx[None,:,None],idx[None,None,:]]=x;return out
def inv(x):return fft.ifftn(x,axes=(-3,-2,-1),norm="forward",workers=1).real
def ff(x):return fft.fftn(x,axes=(-3,-2,-1),norm="forward",workers=1)
def take(x):return x[:,idx[:,None,None],idx[None,:,None],idx[None,None,:]]*g.mask
def adv(physical,b):
 B=embed(b);out=np.zeros_like(physical)
 for l in range(3):out+=physical[l]*inv(1j*k[l]*B)
 return out
def ip(x,y):return float(np.sum((x.conj()*y).real))
def pip(x,y):return float(np.mean(np.sum(x*y,axis=0)))
U=ip(u,u);Z=ip(u,g.q*u);Up=-2*NU*Z
assert abs(U-row["U"])<1e-8 and abs(Z-row["Z"])<1e-8
phys=inv(embed(u));Au=adv(phys,u);NL=-project(take(ff(Au)),g.k,g.q);native,_=g.nonlin(u)
assert np.linalg.norm(NL-native)<1e-9*max(1.,np.linalg.norm(native))
Nv=-NU*g.q*u;v=NL+Nv;vp=inv(embed(v));vpN=inv(embed(NL));vpV=inv(embed(Nv))
Av=adv(phys,v);Atu=adv(vp,u);Ndot=-project(take(ff(Av+Atu)),g.k,g.q)
NdotN=-project(take(ff(adv(phys,NL)+adv(vpN,u))),g.k,g.q)
NdotV=-project(take(ff(adv(phys,Nv)+adv(vpV,u))),g.k,g.q)
assert np.linalg.norm(Ndot-NdotN-NdotV)<1e-9*max(1.,np.linalg.norm(Ndot))
# Exact fixed partition of all occupied native modes.
masks=[(g.q>lo)&(g.q<=hi)&g.mask for lo,hi in ((0,1),(1,4),(4,16),(16,64),(64,256),(256,10**9))]
assert np.max(abs(u[:,g.q==0]))<1e-12
uf=[u*m for m in masks];vf=[v*m for m in masks];up=[inv(embed(x)) for x in uf];vpf=[inv(embed(x)) for x in vf]
J=np.zeros((6,6));recv=np.zeros_like(J);advect=np.zeros_like(J);donor=np.zeros_like(J)
for j in range(6):
 Aj=adv(phys,uf[j]);Atj=adv(vp,uf[j]);Avj=adv(phys,vf[j])
 for i in range(6):
  J[i,j]=-pip(up[i],Aj)/U;recv[i,j]=-pip(vpf[i],Aj)/U;advect[i,j]=-pip(up[i],Atj)/U;donor[i,j]=-pip(up[i],Avj)/U
norm=-Up/U*J;Jp=recv+advect+donor+norm
assert np.max(abs(J+J.T))<1e-8 and np.max(abs(Jp+Jp.T))<1e-8
net=np.array([ip(x,NL)/U for x in uf]);netp=np.array([(ip(y,NL)+ip(x,Ndot))/U-Up/U*ip(x,NL)/U for x,y in zip(uf,vf)])
assert np.max(abs(J.sum(axis=1)-net))<1e-8 and np.max(abs(Jp.sum(axis=1)-netp))<1e-8
energy=np.array([ip(x,x) for x in uf]);edot=np.array([2*ip(x,y) for x,y in zip(uf,vf)])
edot_nonlinear=2*U*net;edot_viscous=np.array([-2*NU*ip(x,g.q*x) for x in uf]);assert np.max(abs(edot-edot_nonlinear-edot_viscous))<1e-8
weighted=[]
# For skew A=(u·grad), <L^s u,N>=−1/2 <u,[L^s,A]u>.
# Derivative explicitly differentiates all three factors; A_t=v·grad.
for s in (0,1,2):
 Lu=g.q**s*u;Lv=g.q**s*v;Au_s=adv(phys,Lu);Av_s=adv(phys,Lv);Atu_s=adv(vp,Lu)
 Lphys=inv(embed(Lu));Lvphys=inv(embed(Lv))
 P=ip(Lu,NL);Pp=ip(Lv,NL)+ip(Lu,Ndot)
 PpN=ip(g.q**s*NL,NL)+ip(Lu,NdotN);PpV=ip(g.q**s*Nv,NL)+ip(Lu,NdotV)
 comm=-.5*(pip(Lphys,Au)-pip(phys,Au_s))
 commterms=[-.5*(pip(Lvphys,Au)-pip(vp,Au_s)),-.5*(pip(Lphys,Atu)-pip(phys,Atu_s)),-.5*(pip(Lphys,Av)-pip(phys,Av_s))]
 err=comm-P;errp=sum(commterms)-Pp
 assert abs(err)<1e-8*max(1.,abs(P)) and abs(errp)<1e-8*max(1.,abs(Pp))
 assert abs(PpN+PpV-Pp)<1e-8*max(1.,abs(Pp))
 if s in (1,2):
  kr,kp=("P","Pprime") if s==1 else ("GA","GAprime")
  assert abs(P-row[kr])<1e-8*max(1.,abs(P)) and abs(Pp-row[kp])<1e-8*max(1.,abs(Pp))
 weighted.append(dict(power=s,production=P,production_prime=Pp,prime_from_nonlinear_v=PpN,prime_from_viscous_v=PpV,commutator=comm,commutator_prime_receiver_advect_donor=commterms,commutator_error=err,commutator_prime_error=errp,normalized=P/U,normalized_prime=Pp/U-Up/U*P/U))
out=dict(scope="Exact native Galerkin identities with complete padded advection, full projected N_t; numerical endpoint native derivatives, not secants or complete continuum. Fixed bands no moving-cut derivative assumptions. Each derivative and stock evolution signed.",t=a.t,tag=a.tag,n=n,source_sha=a.sha,source_anchor_sha=hist["source_anchor_sha"],U=U,Z=Z,Uprime=Up,band_energy=energy.tolist(),band_energy_prime=edot.tolist(),band_energy_prime_nonlinear=edot_nonlinear.tolist(),band_energy_prime_viscous=edot_viscous.tolist(),J=J.tolist(),Jprime=Jp.tolist(),receiver_derivative=recv.tolist(),advector_derivative=advect.tolist(),donor_derivative=donor.tolist(),normalization_derivative=norm.tolist(),J_antisymmetry_error=float(np.max(abs(J+J.T))),Jprime_antisymmetry_error=float(np.max(abs(Jp+Jp.T))),native_band_net=net.tolist(),native_band_net_prime=netp.tolist(),net_error=float(np.max(abs(J.sum(axis=1)-net))),netprime_error=float(np.max(abs(Jp.sum(axis=1)-netp))),weighted=weighted)
Path("temporal_shell_edges.json").write_text(json.dumps(out,indent=2));print("TEMPORAL_SHELL_EDGES",json.dumps(out),flush=True)
