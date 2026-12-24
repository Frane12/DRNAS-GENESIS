"""Same accepted t=.045 Fourier field. All ledgers restart at anchor.
Periodic spherical Galerkin RK4, rFFT representation; compare to full FFT.
Fixed actual matched substeps with strict CFL/stage tail guards.
"""
import argparse, csv, hashlib, json, os, time
from pathlib import Path
import numpy as np
from scipy import fft
NU=1e-8
AX=(-3,-2,-1)
HASH="b0dffbdc5c6df5fe1b78c769a24f92ecd1476acd22221994ba2c713c6478577c"
def sha(p):
 return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def cross(a,b):
 return np.stack((a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]))
class Grid:
 def __init__(self,n,workers=3):
  self.n=n; self.cut=n//3-1; self.workers=workers
  k=fft.fftfreq(n,1/n).round(); r=fft.rfftfreq(n,1/n).round()
  self.k=[k[:,None,None],k[None,:,None],r[None,None,:]]
  self.q=sum(x*x for x in self.k)
  self.invq=np.divide(1,self.q,out=np.zeros_like(self.q),where=self.q>0)
  self.weights=np.ones(n//2+1);self.weights[1:-1]=2
  self.mask=self.q<=self.cut**2; self.tail=self.q>=(.8*self.cut)**2
 def fwd(self,x): return fft.rfftn(x,axes=AX,norm='forward',workers=self.workers)
 def inv(self,x): return fft.irfftn(x,s=(self.n,)*3,axes=AX,norm='forward',workers=self.workers)
 def curl(self,x): return 1j*cross(self.k,x)
 def project(self,x):
  div=sum(k*v for k,v in zip(self.k,x))*self.invq
  for i in range(3): x[i]-=self.k[i]*div
  return x
 def nonlinear(self,u):
  return self.project(self.fwd(cross(self.inv(u),self.inv(self.curl(u)))))
 def rhs(self,u):
  return self.mask*(self.nonlinear(u)-NU*self.q*u)
 def sum(self,x): return float(np.sum(x*self.weights))
 def inner(self,x,y): return self.sum(np.sum((x.conj()*y).real,axis=0))
 def spectrum(self,u): return np.sum(abs(u)**2,axis=0)
 def diag(self,u):
  spec=self.spectrum(u); E=.5*self.sum(spec); Z=self.sum(spec*self.q); D=NU*self.sum(spec*self.q**2)
  b=self.nonlinear(u); P=self.inner(self.q*u,b); H=P-D
  return dict(E=E,Z=Z,P=P,D=D,H=H,Jprime=max(H,0)**2/Z**3,tail=self.tail_ratio(u),cfl_speed=self.sum(np.sqrt(spec)),div=float(np.max(abs(sum(k*x for k,x in zip(self.k,u))))))
 def tail_ratio(self,u):
  p=self.spectrum(u)*self.q**2
  return self.sum(p*self.tail)/max(self.sum(p),1e-300)
 def load(self,anchor):
  a=np.load(anchor);m=int(a['n']); old=a['u'][:,:,:,:m//2+1]; assert self.n>=m
  ix=np.arange(m);ix=np.where(ix<m//2,ix,ix-m)%self.n
  out=np.zeros((3,self.n,self.n,self.n//2+1),complex)
  out[np.ix_(np.arange(3),ix,ix,np.arange(m//2+1))]=old
  assert np.max(abs(out*(~self.mask)))<1e-15
  return out,float(a['t'])
 def full(self,u):
  # positive k_z stored; negative k_z constructed from reality relation
  n=self.n;out=np.empty((3,n,n,n),complex);out[:,:,:,:n//2+1]=u
  ix=(-np.arange(n))%n
  out[:,:,:,n//2+1:]=np.conj(u[:,ix][:,:,ix][:,:,:,1:n//2][:,:,:,::-1])
  return out
def atomic_json(path,obj):
 tmp=path.with_suffix('.tmp');tmp.write_text(json.dumps(obj,indent=2));os.replace(tmp,path)
def run(args):
 p=Path(args.anchor);anchor_hash=args.anchor_sha or HASH;assert sha(p)==anchor_hash
 if args.anchor_sha:
  meta=json.loads(p.with_suffix('.json').read_text());assert meta['checkpoint_sha256']==anchor_hash
  assert abs(float(np.load(p)['t'])-meta['row']['t'])<1e-14
 g=Grid(args.n,args.workers);u,t0=g.load(p);out=Path(args.out);out.mkdir(parents=True,exist_ok=True)
 d=g.diag(u);Z0=M=d['Z'];J=Jr=Cenergy=0.;lastZ=Z0
 # step represented exactly by integer ticks, no hidden CFL clipping.
 t=t0; rows=[]; accepted=[]; reason='target'; wall=time.time()
 count=int(round((args.T-t0)/args.dt));assert abs(t0+count*args.dt-args.T)<1e-12
 def save(step,d,reason):
  row=dict(step=step,t=t,**d,J_segment=J,Jr_segment=Jr,M_segment=M,L_segment=float(np.log(M/Z0)),energy_integral_segment=Cenergy,energy_balance_error=d['E']-rows[0]['E']+Cenergy if rows else 0.)
  rows.append(row)
  # immutable paired state and metadata, metadata published only after state
  base=out/f"state_{step:06d}"
  tmp=base.with_suffix('.tmp.npz');np.savez_compressed(tmp,u=g.full(u),t=t,nu=NU,n=g.n,cut=g.cut);os.replace(tmp,base.with_suffix('.npz'))
  atomic_json(base.with_suffix('.json'),dict(anchor_sha256=anchor_hash,anchor_time=t0,step=step,dt=args.dt,gate=args.gate,reason=reason,n=g.n,cut=g.cut,recordM=M,Z0_segment=Z0,segment_only=True,checkpoint_sha256=sha(base.with_suffix('.npz')),row=row))
  atomic_json(out/'progress.json',dict(reason=reason,rows=rows,accepted_h=accepted,dt=args.dt,anchor_sha256=anchor_hash,n=g.n,cut=g.cut,gate=args.gate,target=args.T,elapsed=time.time()-wall))
  print(g.n,args.dt,step,t, 'H',d['H'],'tail',d['tail'],'Jseg',J,'reason',reason,flush=True)
 save(0,d,'anchor')
 for j in range(1,count+1):
  if args.wall_minutes is not None and time.time()-wall>=60*args.wall_minutes:reason='wall budget';break
  h=args.dt
  if h*g.cut*d['cfl_speed']>.2:reason='CFL cap';break
  k1=g.rhs(u);v2=u+.5*h*k1
  if g.tail_ratio(v2)>args.gate:reason='stage2 tail';break
  k2=g.rhs(v2);v3=u+.5*h*k2
  if g.tail_ratio(v3)>args.gate:reason='stage3 tail';break
  k3=g.rhs(v3);v4=u+h*k3
  if g.tail_ratio(v4)>args.gate:reason='stage4 tail';break
  k4=g.rhs(v4);un=u+h/6*(k1+2*k2+2*k3+k4)
  if g.tail_ratio(un)>args.gate:reason='endpoint tail';break
  if not np.isfinite(un).all():reason='nonfinite';break
  dn=g.diag(un); dJ=h*(d['Jprime']+dn['Jprime'])/2;J+=dJ
  if dn['Z']>M:
   Jr+=dJ*min(1,max(0,(dn['Z']-M)/max(dn['Z']-lastZ,1e-300)));M=dn['Z']
  Cenergy+=NU*h*(d['Z']+dn['Z'])/2;lastZ=dn['Z']
  u=un;d=dn;t=t0+j*h;accepted.append(h)
  if j%args.every==0 or j==count:save(j,d,'target' if j==count else 'running')
  del k1,k2,k3,k4,v2,v3,v4
 step=len(accepted)
 if rows[-1]['step']!=step:save(step,d,reason)
 elif reason!='target':
  last=json.loads((out/'progress.json').read_text());last['reason']=reason;atomic_json(out/'progress.json',last)
 atomic_json(out/'terminal.json',dict(reason=reason,time=t,n=g.n,dt=args.dt,accepted_steps=step,accepted_h=accepted,anchor_sha256=anchor_hash,rows=rows,elapsed=time.time()-wall))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--anchor',required=True);p.add_argument('--anchor-sha');p.add_argument('--out',required=True);p.add_argument('--n',type=int,required=True);p.add_argument('--dt',type=float,required=True);p.add_argument('--T',type=float,required=True);p.add_argument('--every',type=int,default=10);p.add_argument('--gate',type=float,default=1e-4);p.add_argument('--workers',type=int,default=3);p.add_argument('--wall-minutes',type=float);run(p.parse_args())
