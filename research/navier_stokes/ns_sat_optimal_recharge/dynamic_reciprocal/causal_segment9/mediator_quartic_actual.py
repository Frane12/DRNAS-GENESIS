"""Full mediator shell tensor and genuine quartic vs Duhamel-generated cubic-source remainder.
Actual fixed-window native t_a→t_b, exact endpoints, all accepted native source rows.
Heat cubic coefficients grouped by exact integer sum of triad eigenvalues;
second Picard Duhamel z2 at endpoint yields genuine homogeneous quartic source.
Full generated difference is quartic and higher, not mislabeled pure quartic.
"""
import argparse,json,math,hashlib,time
from pathlib import Path
import numpy as np
from scipy import fft
from triple_root_center_nemesis import Solver,NU,project
p=argparse.ArgumentParser();p.add_argument("--t",type=int,required=True);p.add_argument("--ta",type=int,required=True);p.add_argument("--asha",required=True);p.add_argument("--bsha",required=True);a=p.parse_args()
def sha(p):
 with open(p,"rb") as h:return hashlib.file_digest(h,"sha256").hexdigest()
af=next(Path("left").rglob("*terminal.npz"));bf=next(Path("right").rglob("*terminal.npz"));assert sha(af)==a.asha and sha(bf)==a.bsha
hist=json.loads(next(Path("right").rglob("*history.json")).read_text());rr=hist["rows"];assert hist["source_anchor_sha"]==a.asha and abs(rr[0]["t"]-a.ta)<1e-12 and rr[-1]["t"]==a.t
old=json.loads(next(Path("edge").rglob("temporal_shell_edges.json")).read_text());assert old["source_sha"]==a.bsha
with np.load(af) as z:ua=z["u"].copy();n=int(z["n"]);assert float(z["t"])==a.ta
with np.load(bf) as z:u=z["u"].copy();assert int(z["n"])==n and float(z["t"])==a.t
g=Solver(n);assert n==48 and np.max(abs(ua[:,~g.mask]))==0 and np.max(abs(u[:,~g.mask]))==0.
tau=a.t-a.ta;cuts=[(0,1),(1,4),(4,16),(16,64),(64,256),(256,10**9)];masks=[(g.q>lo)&(g.q<=hi)&g.mask for lo,hi in cuts]
# Genuine exact-support triad coefficient grouping; no amplitude or phase truncation.
K=g.cut;D=2*K+1;coords=np.stack(np.broadcast_arrays(*g.k),axis=-1)[g.mask].astype(np.int32);lam=g.q[g.mask].astype(np.int32);uc=ua[:,g.mask].T.copy();M=len(lam)
mapping=np.full((D,D,D),-1,np.int32);mapping[tuple((coords+K).T)]=np.arange(M)
band=np.searchsorted([1,4,16,64,256],lam,side="left");B=3*K*K+1;coeff=np.zeros((6,B));z2=np.zeros((M,3),complex)
wall=time.monotonic()
for i,(pvec,lp,up) in enumerate(zip(coords,lam,uc)):
 kv=coords+pvec;lk=np.sum(kv*kv,axis=1);keep=lk<=K*K;ids=mapping[tuple((kv[keep]+K).T)];assert np.min(ids)>=0
 qv=coords[keep];lq=lam[keep];lk=lk[keep];vq=uc[keep];conv=-1j*np.sum(qv*up,axis=1)[:,None]*vq
 c=np.sum(np.conj(uc[ids])*conv,axis=1).real;bins=band[ids]*B+(lp+lq+lk)
 coeff+=np.bincount(bins,weights=c,minlength=6*B).reshape(6,B)
 x=-NU*(lp+lq-lk)*tau;exprel=np.ones_like(x,dtype=float);np.divide(np.expm1(x),x,out=exprel,where=x!=0);fac=np.exp(-NU*lk*tau)*tau*exprel
 for cidx in range(3):np.add.at(z2[:,cidx],ids,conv[:,cidx]*fac)
 if i%2048==0:print("ACTUAL_TRIAD_GROUP_PROGRESS",i,M,time.monotonic()-wall,flush=True)
z2f=np.zeros_like(u);z2f[:,g.mask]=z2.T;z2f=project(z2f,g.k,g.q)
# Compare all original grouped coefficients at local window t_a to actual native signed receiving bands.
initial=np.array([v[0] for v in rr[0]["shell_signed"]]);assert np.max(abs(coeff.sum(axis=1)-initial))<1e-8
outrows=[];In=np.zeros(6);Ih=np.zeros(6);Ig=np.zeros(6)
for x in rr:
 dt=x["t"]-a.ta;heatcoeff=coeff@np.exp(-NU*np.arange(B)*dt);native=np.array([v[0] for v in x["shell_signed"]]);gen=native-heatcoeff;U=x["U"]
 assert abs(heatcoeff.sum())<1e-8 and abs(native.sum())<1e-8 and abs(gen.sum())<1e-8
 y=dict(t=x["t"],U=U,actual=native.tolist(),inherited_heat=heatcoeff.tolist(),Duhamel_generated_quartic_and_higher=gen.tolist(),actual_normalized=(native/U).tolist(),heat_normalized_same_U=(heatcoeff/U).tolist(),generated_normalized_same_U=(gen/U).tolist())
 if outrows:
  prev=outrows[-1];h=x["t"]-prev["t"];In+=h*(native/U+np.array(prev["actual_normalized"]))/2;Ih+=h*(heatcoeff/U+np.array(prev["heat_normalized_same_U"]))/2;Ig+=h*(gen/U+np.array(prev["generated_normalized_same_U"]))/2
 outrows.append(y)
assert np.max(abs(In-Ih-Ig))<1e-8
# Complete native shell mediator tensor and local derivative at actual terminal field.
N=2*n;k0=np.fft.fftfreq(n,1/n).astype(int);idx=k0%N;kv=np.fft.fftfreq(N,1/N).astype(int);k=np.meshgrid(kv,kv,kv,indexing="ij",sparse=True)
def embed(x):
 out=np.zeros((3,N,N,N),complex);out[:,idx[:,None,None],idx[None,:,None],idx[None,None,:]]=x;return out
def inv(x):return fft.ifftn(x,axes=(-3,-2,-1),norm="forward",workers=1).real
def gradients(b):
 q=embed(b);return [inv(1j*k[l]*q) for l in range(3)]
def adv(ad,grad):return sum(ad[l]*grad[l] for l in range(3))
def pair(x,y):return float(np.mean(np.sum(x*y,axis=0)))
def receive(uf,force):return np.array([-pair(x,force) for x in uf])
v,NL,_=g.rhs(u);U=float(np.sum(abs(u)**2));Up=-2*NU*float(np.sum(abs(u)**2*g.q));assert abs(U-rr[-1]["U"])<1e-9
uf=[u*m for m in masks];vf=[v*m for m in masks];up=[inv(embed(x)) for x in uf];vp=[inv(embed(x)) for x in vf]
J=np.zeros((6,6,6));R=np.zeros_like(J);A=np.zeros_like(J);Dtor=np.zeros_like(J)
for j in range(6):
 gu=gradients(uf[j]);gv=gradients(vf[j])
 for m in range(6):
  force=adv(up[m],gu);J[:,j,m]=receive(up,force)/U;R[:,j,m]=receive(vp,force)/U;A[:,j,m]=receive(up,adv(vp[m],gu))/U;Dtor[:,j,m]=receive(up,adv(up[m],gv))/U
Norm=-Up/U*J;Jp=R+A+Dtor+Norm
anti=max(float(np.max(abs(J+J.swapaxes(0,1)))),float(np.max(abs(Jp+Jp.swapaxes(0,1)))));assert anti<1e-8
err=float(np.max(abs(J.sum(axis=2)-np.array(old["J"]))));errp=float(np.max(abs(Jp.sum(axis=2)-np.array(old["Jprime"]))));assert max(err,errp)<1e-8
# Endpoint exact telescoping of actual cubic source minus heat-inherited.
heat=ua*np.exp(-NU*g.q*tau);z=u-heat;hp=inv(embed(heat));zp=inv(embed(z));upfull=inv(embed(u));hrecv=[inv(embed(heat*m)) for m in masks];zrecv=[inv(embed(z*m)) for m in masks];z2p=inv(embed(z2f));z2recv=[inv(embed(z2f*m)) for m in masks]
gh=gradients(heat);gz=gradients(z);gz2=gradients(z2f)
T_hhh=receive(hrecv,adv(hp,gh));generated_terms=[receive(zrecv,adv(hp,gh)),receive(up,adv(zp,gh)),receive(up,adv(upfull,gz))]
pure_quartic_terms=[receive(z2recv,adv(hp,gh)),receive(hrecv,adv(z2p,gh)),receive(hrecv,adv(hp,gz2))]
gen=np.sum(generated_terms,axis=0);pure=np.sum(pure_quartic_terms,axis=0);higher=gen-pure
assert np.max(abs(T_hhh-np.array(outrows[-1]["inherited_heat"])))<1e-8 and np.max(abs(gen-np.array(outrows[-1]["Duhamel_generated_quartic_and_higher"])))<1e-8
result=dict(scope="Exact native retained triad support, complete actual endpoint mediator tensor and derivative, grouped heat-inherited cubic law and genuine z2 homogeneous quartic endpoint; generated difference includes quartic plus higher terms. Full accepted native transfer vs grouped heat evaluated every actual time, trapezoid signed integrals numerical. No invented intermediate fields, no actual C or continuum proof.",ta=a.ta,t=a.t,source_sha=[a.asha,a.bsha],initial_coefficient_error=float(np.max(abs(coeff.sum(axis=1)-initial))),mediator_tensor=J.tolist(),mediator_derivative=Jp.tolist(),receiver_derivative=R.tolist(),advector_derivative=A.tolist(),donor_derivative=Dtor.tolist(),normalization_derivative=Norm.tolist(),mediator_antisymmetry_error=anti,edge_recovery_error=err,edge_derivative_recovery_error=errp,heat_group_coefficients=coeff.tolist(),endpoint_heat=T_hhh.tolist(),endpoint_generated=gen.tolist(),endpoint_generated_terms=[x.tolist() for x in generated_terms],endpoint_genuine_quartic=pure.tolist(),endpoint_genuine_quartic_terms=[x.tolist() for x in pure_quartic_terms],endpoint_higher_generated=higher.tolist(),actual_integral_same_U=In.tolist(),heat_integral_same_U=Ih.tolist(),generated_integral_same_U=Ig.tolist(),integral_split_error=(In-Ih-Ig).tolist(),rows=outrows)
Path("mediator_quartic_actual.json").write_text(json.dumps(result,indent=2));print("MEDIATOR_QUARTIC_ACTUAL",json.dumps({k:v for k,v in result.items() if k not in ("rows","heat_group_coefficients","mediator_tensor","mediator_derivative","receiver_derivative","advector_derivative","donor_derivative","normalization_derivative")}),flush=True)
