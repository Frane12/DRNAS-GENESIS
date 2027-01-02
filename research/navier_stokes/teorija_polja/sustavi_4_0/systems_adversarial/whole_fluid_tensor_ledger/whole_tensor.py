"""Whole-space tensor ledger; same periodic Galerkin evolution; exact RK quadratic bookkeeping.
case 'decay' uses normalized U; case 'K5' uses original opt09 ε=1. All matrices means over box.
"""
import numpy as np,json,sys,os
from scipy.fft import fftn,ifftn,fftfreq,irfftn
N=int(sys.argv[1]);dt=float(sys.argv[2]);case=sys.argv[3];out=sys.argv[4]
eps,nu,H=(.01,.1,1.1) if case=='decay' else (1.,.0001,.55)
ks=np.rint(fftfreq(N)*N).astype(int);k=np.array(np.meshgrid(ks,ks,ks,indexing='ij'));k2=np.sum(k*k,axis=0);mask=np.max(abs(k),axis=0)<=(N-1)//3;ki=1j*k
ft=lambda a:fftn(a,axes=(-3,-2,-1),workers=2)
ift=lambda a:ifftn(a,axes=(-3,-2,-1),workers=2).real
cross=lambda a,b:np.cross(a,b,axisa=0,axisb=0,axisc=0)
curl=lambda v:cross(ki,v)
proj=lambda v:(v-k*np.sum(k*v,axis=0)/np.where(k2==0,1,k2))*mask
grad=lambda v:ift(v[:,None]*ki[None])
def rhs(v):
 u=ift(v);w=ift(curl(v));return eps*proj(ft(cross(u,w)))-nu*k2*v
def initial():
 if case=='K5':
  raw=np.load('nemesis_refine/opt09.npz');u=np.zeros((3,N,N,N//2+1),complex)
  for m,a in zip(raw['modes'].T,raw['a'].T):
   if np.any(a):u[:,m[0]%N,m[1]%N,m[2]]=a*N**3
  return proj(ft(irfftn(u,s=(N,N,N),axes=(-3,-2,-1),workers=2)))
 fixture=json.load(open('constructed.json'));v=np.zeros((3,N,N,N),complex)
 for K,w,phase in zip(fixture['modes'],fixture['amps'],fixture['phases']):
  K=np.array(K); w=np.array(w);u=-np.cross(K,w)/(K@K);coef=u*np.exp(1j*phase)/(2j)*N**3
  v[(slice(None),*tuple(K%N))]+=coef;v[(slice(None),*tuple(-K%N))]+=coef.conj()
 return proj(v)
def sm(a,b): # real mean of symmetric spectral product, Parseval
 z=a.reshape(3,-1)@b.reshape(3,-1).conj().T/N**6;return (z.real+z.real.T)/2
def real_sm(a,b):
 z=a.reshape(3,-1)@b.reshape(3,-1).T/N**3;return (z+z.T)/2
def data(v,f):
 wh=curl(v);wt=curl(f)
 return dict(G=sm(wh,wh)/2,K=sm(v,v)/2,Gp=sm(wh,wt),Kp=sm(v,f),Gv=sm(wh,-nu*k2*wh),Kv=sm(v,-nu*k2*v))
def check(v,f,d):
 wh=curl(v); w=ift(wh);u=ift(v); A=grad(v)
 S=eps*(A+A.swapaxes(0,1))/2; st=np.einsum('ijxyz,jxyz->ixyz',S,w)
 Gs=real_sm(w,st)
 q=np.einsum('ijxyz,jixyz->xyz',A,A);qh=ft(q)*mask
 Hgrad=ift(ki*qh/np.where(k2==0,1,k2))
 Kp=-eps*real_sm(u,Hgrad)
 # independent projected high product/advection cancellation in whole domain using exact cubic zero mode
 adv=eps*np.einsum('ijxyz,jxyz->ixyz',grad(wh),u)
 advg=real_sm(w,adv)
 advk=eps*real_sm(u,np.einsum('ijxyz,jxyz->ixyz',A,u))
 # modal sector by disjoint |k|; conservation of summed tensor transfer, K and G have separate ledgers
 shell=[]
 kn=np.sqrt(k2)
 for lo,hi in [(0,3),(3,6),(6,9),(9,15),(15,1e9)]:
  m=(kn>=lo)&(kn<hi);vb=v*m;fb=f*m;wb=wh*m;wfb=curl(fb)
  shell.append(dict(lo=lo,hi=hi,K=(sm(vb,vb)/2).tolist(),G=(sm(wb,wb)/2).tolist(),Kp=sm(vb,fb).tolist(),Gp=sm(wb,wfb).tolist()))
 return dict(Gs_direct=Gs.tolist(),Kp_direct=Kp.tolist(),G_closure=float(np.max(abs(d['Gp']-Gs-d['Gv']))),K_closure=float(np.max(abs(d['Kp']-Kp-d['Kv']))),AdvG=float(np.max(abs(advg))),AdvK=float(np.max(abs(advk))),pressure_trace=float(np.trace(Kp)),shell=shell,tail=float(np.sum((np.max(abs(k),axis=0)>.8*((N-1)//3))*k2*abs(v)**2)/np.sum(k2*abs(v)**2)))
def step(v):
 f1=rhs(v);v2=v+dt*f1/2;f2=rhs(v2);v3=v+dt*f2/2;f3=rhs(v3);v4=v+dt*f3;f4=rhs(v4)
 fs=[f1,f2,f3,f4];vs=[v,v2,v3,v4];wts=np.array([1,2,2,1])/6
 ds=[data(a,b) for a,b in zip(vs,fs)];d={key:dt*sum(w*x[key] for w,x in zip(wts,ds)) for key in ['Gp','Kp','Gv','Kv']}
 # explicit RK4 quadratic correction. No residual reconstructed by endpoint subtraction.
 def correction(fs):
  avg=(fs[0]+2*fs[1]+2*fs[2]+fs[3])/6
  return dt**2*(sm(avg,avg)/2-wts[1]*.5*sm(fs[0],fs[1])-wts[2]*.5*sm(fs[1],fs[2])-wts[3]*sm(fs[2],fs[3]))
 d['G_rk']=correction([curl(a) for a in fs]);d['K_rk']=correction(fs)
 d['Gs']=d['Gp']-d['Gv'];d['Kpressure']=d['Kp']-d['Kv']
 return v+dt*(f1+2*f2+2*f3+f4)/6,d
v=initial();records=[];total={k:np.zeros((3,3)) for k in ['Gp','Kp','Gv','Kv','G_rk','K_rk','Gs','Kpressure']}
d0=data(v,rhs(v))
def rec(t):
 f=rhs(v);d=data(v,f);r={k:a.tolist() for k,a in d.items()};r.update(check(v,f,d));r['t']=t
 r['cumulative']={k:a.tolist() for k,a in total.items()}
 r['G_endpoint_error']=float(np.max(abs(d['G']-d0['G']-total['Gs']-total['Gv']-total['G_rk'])))
 r['K_endpoint_error']=float(np.max(abs(d['K']-d0['K']-total['Kpressure']-total['Kv']-total['K_rk'])))
 records.append(r); tmp=out+'.tmp';json.dump(dict(N=N,dt=dt,case=case,eps=eps,nu=nu,records=records),open(tmp,'w'));os.replace(tmp,out)
rec(0)
for i in range(1,round(H/dt)+1):
 v,d=step(v)
 for key in total:total[key]+=d[key]
 if case=='decay':every=max(1,round(.02/dt))
 else:every=max(1,round(.01/dt))
 if i%every==0:
  rec(i*dt)
  if i%max(1,round(.1/dt))==0:
   a=records[-1];print(case,N,dt,i*dt,np.trace(a['G']),np.linalg.eigvalsh(a['Gp']),a['G_closure'],a['K_closure'],flush=True)
 if i==round(H/dt) and i%every:rec(i*dt)
print('COMPLETE',case,N,dt,flush=True)
