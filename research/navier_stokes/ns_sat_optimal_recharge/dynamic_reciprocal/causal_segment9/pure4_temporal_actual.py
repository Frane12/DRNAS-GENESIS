"""Exact grouped pure fourth-degree temporal coefficient on actual native windows.
Full original nonlinearity retained. Group by integer sums and parity.
Every actual accepted time evaluated; no fake intermediate fields.
Illustrative frozen HHHH owner separate from full native source.
"""
import argparse,json,math,hashlib,time,gc
from pathlib import Path
import numpy as np
from scipy import fft
from triple_root_center_nemesis import Solver,NU,project
p=argparse.ArgumentParser();p.add_argument("--t",type=int,required=True);p.add_argument("--ta",type=int,required=True);p.add_argument("--asha",required=True);p.add_argument("--bsha",required=True);p.add_argument("--tag",required=True);p.add_argument("--cb",type=float,required=True);a=p.parse_args()
def sha(p):
 with open(p,"rb") as h:return hashlib.file_digest(h,"sha256").hexdigest()
af=next(Path("left").rglob("*terminal.npz"));bf=next(Path("right").rglob("*terminal.npz"));assert sha(af)==a.asha and sha(bf)==a.bsha
hist=json.loads(next(Path("right").rglob("*history.json")).read_text());rr=hist["rows"];assert hist["source_anchor_sha"]==a.asha and rr[0]["t"]==a.ta and rr[-1]["t"]==a.t
with np.load(af) as z:ua=z["u"].copy();n=int(z["n"]);assert float(z["t"])==a.ta
with np.load(bf) as z:ub=z["u"].copy();assert int(z["n"])==n and float(z["t"])==a.t
g=Solver(n);assert n==48 and np.max(abs(ua[:,~g.mask]))==0. and np.max(abs(ub[:,~g.mask]))==0.
tau=np.array([r["t"]-a.ta for r in rr]);actual=np.array([[z[0] for z in r["shell_signed"]] for r in rr]);U=np.array([r["U"] for r in rr])
c0=1.3601691549178532;theta=1/12;beta=3/4;Lambda0=1.;Lambda1=4.;Kstar=4.
ratio=a.cb/c0;lo=Lambda0*ratio**theta;hi=Lambda1*ratio**beta;rec_lo=a.cb/2;rec_hi=4*Kstar*a.cb
assert rr[-1]["U"]*rr[-1]["A"]/rr[-1]["Z"]**2<Kstar
H=g.mask&(g.q>=lo**2)&(g.q<=hi**2);Rec=H&(g.q>=rec_lo)&(g.q<=rec_hi)
print("FROZEN_ILLUSTRATIVE_HHHH",dict(lo=lo,hi=hi,rec_lo=rec_lo,rec_hi=rec_hi,H_modes=int(H.sum()),Rec_modes=int(Rec.sum())),flush=True)
def group(active,receiving,label):
 K=g.cut;D=2*K+1;S=K*K+1
 coords=np.stack(np.broadcast_arrays(*g.k),axis=-1)[active].astype(np.int32);lam=g.q[active].astype(np.int32);u=ua[:,active].T.copy();M=len(lam)
 mapping=np.full((D,D,D),-1,np.int32);mapping[tuple((coords+K).T)]=np.arange(M)
 bands=np.searchsorted([1,4,16,64,256],lam,side="left");rec=receiving[active]
 # Parity compression is exact: each sum of two λ has parity of the third in a retained triad.
 # C: complete quadratic source at intermediate k; G_a/G_d: outer cubic derivative coefficients.
 C=np.zeros((M,3,S),np.complex128);Ga=np.zeros((5,M,3,S),np.complex128);Gd=np.zeros_like(Ga)
 wall=time.monotonic()
 for i,(pvec,lp,up) in enumerate(zip(coords,lam,u)):
  kv=coords+pvec;lk0=np.sum(kv*kv,axis=1);keep=np.flatnonzero(lk0<=K*K)
  ids=mapping[tuple((kv[keep]+K).T)];valid=ids>=0;qi=keep[valid];ki=ids[valid]
  if not len(qi):continue
  qv=coords[qi];lq=lam[qi];lk=lam[ki];vq=u[qi];vk=u[ki];qdot=np.sum(qv*up,axis=1);conv=-1j*qdot[:,None]*vq
  sb=(lp+lq)//2;assert np.all((lp+lq)%2==lk%2)
  # k=p+q injective at each fixed p: no duplicate fancy-index update.
  for j in range(3):C[ki,j,sb]+=conv[:,j]
  # Outer cubic receiver restricted by illustrative owner or all modes.
  keep2=rec[ki];qi=qi[keep2];ki=ki[keep2];qv=qv[keep2];lq=lq[keep2];lk=lk[keep2];vq=vq[keep2];vk=vk[keep2];qdot=qdot[keep2]
  if len(qi):
   bi=bands[ki];assert np.max(bi)<5
   sa=(lq+lk)//2;sd=(lp+lk)//2;assert np.all((lq+lk)%2==lp%2) and np.all((lp+lk)%2==lq%2)
   # Re(conj(z_p)·G_a) and Re(conj(z_q)·G_d).
   pair=np.sum(vk*np.conj(vq),axis=1)
   coeffa=1j*qv*pair[:,None];coeffd=1j*np.conj(qdot)[:,None]*vk
   bin_a=bi*S+sa
   for j in range(3):
    zz=coeffa[:,j];Ga[:,i,j,:]+=np.bincount(bin_a,weights=zz.real,minlength=5*S).reshape(5,S)+1j*np.bincount(bin_a,weights=zz.imag,minlength=5*S).reshape(5,S)
    Gd[bi,qi,j,sd]+=coeffd[:,j] # q-index unique for fixed p
  if i%2048==0:print("GROUP_PROGRESS",label,i,M,time.monotonic()-wall,flush=True)
 print("GROUP_COMPLETE",label,M,time.monotonic()-wall,flush=True)
 initial_B=C.sum(axis=-1);rec_init=np.sum(np.conj(u)*initial_B,axis=1).real;init=np.array([rec_init[(bands==b)&rec].sum() for b in range(6)])
 if label=="full":assert np.max(abs(init-actual[0]))<1e-8
 # Evaluate exact exponentials and exact second Picard integral for each actual accepted time.
 heat=np.zeros((len(tau),6));pure_r=np.zeros_like(heat);pure_a=np.zeros_like(heat);pure_d=np.zeros_like(heat)
 block=32;parity=lam%2;ss=2*np.arange(S)
 for start in range(0,len(tau),block):
  ts=tau[start:start+block];L=len(ts);expo=np.exp(-NU*ss[:,None]*ts);ep=np.exp(-NU*parity[:,None]*ts)
  Bheat=(C.reshape(M*3,S)@expo).reshape(M,3,L)*ep[:,None,:]
  v1=u[:,:,None]*np.exp(-NU*lam[:,None,None]*ts)
  v2=np.zeros((M,3,L),complex)
  for l in np.unique(lam):
   ix=np.flatnonzero(lam==l);x=-NU*((ss+l%2)-l)[:,None]*ts;z=np.ones_like(x);np.divide(np.expm1(x),x,out=z,where=x!=0);fac=np.exp(-NU*l*ts)*ts*z
   v2[ix]=(C[ix].reshape(len(ix)*3,S)@fac).reshape(len(ix),3,L)
  dot=np.sum(coords[:,:,None]*v2,axis=1);np.divide(dot,lam[:,None],out=dot,where=lam[:,None]!=0);dot[lam==0]=0;v2-=coords[:,:,None]*dot[:,None,:]
  Hprod=np.sum((np.conj(v1)*Bheat).real,axis=1);Qrec=np.sum((np.conj(v2)*Bheat).real,axis=1)
  for b in range(5):
   bi=(bands==b)&rec;heat[start:start+L,b]=Hprod[bi].sum(axis=0);pure_r[start:start+L,b]=Qrec[bi].sum(axis=0)
   av=(Ga[b].reshape(M*3,S)@expo).reshape(M,3,L)*ep[:,None,:]
   pure_a[start:start+L,b]=np.sum((np.conj(v2)*av).real,axis=(0,1));del av
   dv=(Gd[b].reshape(M*3,S)@expo).reshape(M,3,L)*ep[:,None,:]
   pure_d[start:start+L,b]=np.sum((np.conj(v2)*dv).real,axis=(0,1));del dv
  if start%128==0:print("EVALUATE_PROGRESS",label,start,len(tau),time.monotonic()-wall,flush=True)
 pure=pure_r+pure_a+pure_d
 return heat,pure,pure_r,pure_a,pure_d
full=group(g.mask,g.mask,"full");gc.collect();assert np.max(abs(full[0].sum(axis=1)))<1e-8 and np.max(abs(full[1].sum(axis=1)))<1e-8
masked=group(H,Rec,"illustrative_HHHH");gc.collect()
# Actual pure masked Q_H(u)−Q_H(v1) at available endpoint using full actual H-masked fields only.
N=2*n;k0=np.fft.fftfreq(n,1/n).astype(int);idx=k0%N;kv=np.fft.fftfreq(N,1/N).astype(int);k=np.meshgrid(kv,kv,kv,indexing="ij",sparse=True)
def embed(x):
 out=np.zeros((3,N,N,N),complex);out[:,idx[:,None,None],idx[None,:,None],idx[None,None,:]]=x;return out
def inv(x):return fft.ifftn(x,axes=(-3,-2,-1),norm="forward",workers=1).real
def take(x):return x[:,idx[:,None,None],idx[None,:,None],idx[None,None,:]]
def adv(u,v):
 up=inv(embed(u));vh=embed(v);out=np.zeros_like(up)
 for l in range(3):out+=up[l]*inv(1j*k[l]*vh)
 return take(fft.fftn(out,axes=(-3,-2,-1),norm="forward",workers=1))
def bil(u,v):return -project(adv(u,v),g.k,g.q)*H
def ip(x,y):return float(np.sum((x.conj()*y).real))
def masked_endpoint(u):
 u=u*H;N=bil(u,u);Ndot=bil(N,u)+bil(u,N)
 bands=[(g.q>lo)&(g.q<=hi)&Rec for lo,hi in ((0,1),(1,4),(4,16),(16,64),(64,256),(256,10**9))]
 C=np.array([ip(u*b,N) for b in bands]);Q=np.array([ip(N*b,N)+ip(u*b,Ndot) for b in bands])
 return C,Q
h=ua*np.exp(-NU*g.q*tau[-1]);Cactual,Qactual=masked_endpoint(ub);Cheat,Qheat=masked_endpoint(h)
assert np.max(abs(Cheat-masked[0][-1]))<1e-8
higher=actual-full[0]-full[1]
def integrate(y):
 q=y/U[:,None];h=np.diff(tau)[:,None]
 trap=lambda z:np.sum(h*(z[:-1]+z[1:])/2,axis=0)
 return dict(signed=trap(q).tolist(),positive=trap(np.maximum(q,0)).tolist(),negative_magnitude=trap(np.maximum(-q,0)).tolist())
totals={name:integrate(v) for name,v in (("actual",actual),("inherited_heat",full[0]),("pure4",full[1]),("pure4_receiver",full[2]),("pure4_advector",full[3]),("pure4_donor",full[4]),("higher_residual",higher),("masked_HHHH_inherited_heat",masked[0]),("masked_HHHH_pure4",masked[1]),("masked_HHHH_pure4_receiver",masked[2]),("masked_HHHH_pure4_advector",masked[3]),("masked_HHHH_pure4_donor",masked[4]))}
split=np.array(totals["actual"]["signed"])-np.array(totals["inherited_heat"]["signed"])-np.array(totals["pure4"]["signed"])-np.array(totals["higher_residual"]["signed"]);assert np.max(abs(split))<1e-8
rows=[dict(t=r["t"],U=r["U"],actual=x.tolist(),heat=h.tolist(),pure4=q.tolist(),pure4_receiver=qr.tolist(),pure4_advector=qa.tolist(),pure4_donor=qd.tolist(),higher=y.tolist(),masked_heat=mh.tolist(),masked_pure4=mq.tolist()) for r,x,h,q,qr,qa,qd,y,mh,mq in zip(rr,actual,*full,higher,masked[0],masked[1])]
result=dict(scope="Exact native retained triad sums evaluated floating at every actual accepted step; grouped pure degree4 DC(v1)[v2] separated from actual cubic remainder using same actual U; signed quadrature numerical. Frozen illustrative HHHH pure4 all external and intermediate restricted; actual masked cubic and instantaneous quartic Q_H(u)−Q_H(v1) endpoint only, not inferred higher HHHH time integral from unrestricted source.",ta=a.ta,t=a.t,tag=a.tag,source_sha=[a.asha,a.bsha],count=len(rr),owner=dict(c0=c0,cb=a.cb,Kstar=Kstar,theta=theta,beta=beta,Lambda0=Lambda0,Lambda1=Lambda1,wavenumber=[lo,hi],receiver_lambda=[rec_lo,rec_hi],H_modes=int(H.sum()),Rec_modes=int(Rec.sum()),nonrecord_illustrative=True),totals=totals,split_error=split.tolist(),endpoint={k:v[-1].tolist() for k,v in (("actual",actual),("heat",full[0]),("pure4",full[1]),("higher",higher),("masked_pure4",masked[1]))},masked_actual_endpoint=dict(cubic_actual=Cactual.tolist(),cubic_heat=Cheat.tolist(),quartic_Q_actual=Qactual.tolist(),quartic_Q_heat=Qheat.tolist(),quartic_higher_Q_difference=(Qactual-Qheat).tolist(),no_masked_time_higher_claim=True),rows=rows)
Path("pure4_temporal.json").write_text(json.dumps(result,indent=2));print("PURE4_TEMPORAL",json.dumps({k:v for k,v in result.items() if k!="rows"}),flush=True)
