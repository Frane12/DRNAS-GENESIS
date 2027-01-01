"""Conventional advective, skew, and native rotational full 3DNS.
Same retained Fourier space, two quadrature grids (alias versus dealiased).
An exact fully 3D Beltrami solution provides a non-singular ground truth.
A separate adversarial IC is from DRNAS worst-three-axis tests."""
import os
for v in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[v]='1'
import numpy as np
from pathlib import Path
import json,argparse,time,sys
def integration_root():
 if os.environ.get('DRNAS_INTEGRATION'):return os.environ['DRNAS_INTEGRATION']
 if os.environ.get('DRNAS_REPO'):return str(Path(os.environ['DRNAS_REPO'])/'runtime/core/integration')
 p=Path(__file__).resolve().parent
 for r in (p,*p.parents):
  if (r/'runtime/core/integration/fluid3d/simultaneous/flow.py').exists():return str(r/'runtime/core/integration')
 return str(p)
sys.path.insert(0,integration_root())
from fluid3d.simultaneous.flow import Mesh,Stage,cross,mv,sym
def inner(g,a,b):return float(np.sum(g.weight*np.real(np.sum(a.conj()*b,axis=0))))
def moments(g,a):return inner(g,a,a)/2,inner(g,g.q*a,a)/2
def beltrami(g,m):
 # non-axis wavevectors of equal length sqrt(2)m, e perpendicular,
 # f=-khat×e => curl U = sqrt(2)m U, all components active.
 modes=np.array([[m,m,0],[m,0,m],[0,m,m]],int)
 e=np.array([[0,0,1],[0,1,0],[1,0,0]],float)
 assert np.all(np.sum(modes*e,axis=1)==0)
 f=-np.cross(modes/np.linalg.norm(modes,axis=1,keepdims=True),e)
 a=np.zeros((3,g.q.size),complex);lookup={tuple(k):i for i,k in enumerate(g.modes.T)}
 for k,e0,f0 in zip(modes,e,f):
  # cos and sin coefficients; kz=0 plane also stores conjugate mode
  j=lookup[tuple(k)];a[:,j]=(e0-1j*f0)/(2*np.sqrt(3))
  if k[2]==0:a[:,lookup[tuple(-k)]]=a[:,j].conj()
 return a
def read_ic(path,g):
 d=np.load(path);src=d['a'];idx={tuple(k):i for i,k in enumerate(d['modes'].T)};a=np.zeros((3,g.q.size),complex)
 for j,k in enumerate(g.modes.T):
  i=idx.get(tuple(k))
  if i is not None:a[:,j]=src[:,i]
 assert abs(np.sum(abs(src)**2)-np.sum(abs(a)**2))<1e-10
 return g.project(a)
def rhs(g,a,nu,form):
 u=g.real(a)
 if form=='rot':N=g.project(g.hat(cross(u,g.real(g.curl(a)))))
 else:
  adv=-g.hat(mv(g.gradient(a),u))
  if form=='skew':
   # Fourier divergence with exact represented derivative;
   # skew form conserves semidiscrete energy even with aliasing.
   prod=g.hat(u[:,None]*u[None,:]);conservative=-1j*np.sum(prod*g.k[None],axis=1)
   N=g.project((adv+conservative)/2)
  elif form=='adv':N=g.project(adv)
  else:raise ValueError(form)
 return N-nu*g.q*a,u,N
def step(g,a,nu,form,h,first=None):
 z=first if first is not None else rhs(g,a,nu,form);R=z[0];b=rhs(g,a+h*R/2,nu,form);c=rhs(g,a+h*b[0]/2,nu,form);d=rhs(g,a+h*c[0],nu,form)
 fields=[a,a+h*R/2,a+h*b[0]/2,a+h*c[0]];RHS=[z,b,c,d];e=[];p=[];vis=[];zs=[]
 for aa,(rr,_,N) in zip(fields,RHS):
  e.append(inner(g,aa,N));p.append(inner(g,g.q*aa,N));vis.append(nu*inner(g,g.q*aa,g.q*aa));zs.append(moments(g,aa)[1])
 integral=h*np.array([e,p,vis,zs])@np.array([1,2,2,1])/6
 return g.project(a+h*(R+2*b[0]+2*c[0]+d[0])/6),integral
def audit(g,a,nu,form,t,E0,Z0,ledger,x0=None,exact=None,first=None,steps=0):
 rr,u,N=first if first is not None else rhs(g,a,nu,form);E,Z=moments(g,a);P=inner(g,g.q*a,N);D=nu*inner(g,g.q*a,g.q*a)
 w=g.curl(a);G=np.einsum('ik,jk,k->ij',w,w.conj(),g.weight).real/2
 wr=g.curl(rr);Gdot=sym(np.einsum('ik,jk,k->ij',w,wr.conj(),g.weight).real)
 energy_injection=inner(g,a,N);div=float(np.sqrt(np.sum(g.weight*abs(np.sum(g.k*a,axis=0))**2)))
 edge=float(np.sum(g.weight[g.edge]*np.sum(abs(w[:,g.edge])**2,axis=0))/max(2*Z,1e-300))
 speed=float(np.max(np.sum(abs(u)*(g.K*g.lens)[:,None,None,None],axis=0)))
 rec=dict(t=t,E=E,Z=Z,Eratio=E/E0,Zratio=Z/Z0,P=P,D=D,rate=P-D,nonlinear_E=energy_injection,div=div,
          E_physics_defect=E-E0+2*nu*ledger[3],E_discrete_defect=E-E0-ledger[0]+2*nu*ledger[3],Z_defect=Z-Z0-ledger[1]+ledger[2],edge=edge,speed=speed,steps=steps,
          G=G.tolist(),Gdot=Gdot.tolist(),min_vorticity_eigen=float(np.linalg.eigvalsh(G)[0]/max(Z,1e-300)))
 if exact is not None:rec['relative_exact_error']=np.sqrt(inner(g,a-exact,a-exact)/max(inner(g,exact,exact),1e-300))
 return rec
def run(K,N,case,m,ic,nu,form,T,dt,cfl,sample,out,fixed=False):
 assert N>2*K
 g=Mesh([N]*3,[1.,1.,1.],limit=np.array([K]*3));a=beltrami(g,m) if case=='beltrami' else read_ic(ic,g);a0=a.copy();E0,Z0=moments(g,a);t=0.;steps=0;ledger=np.zeros(4);rows=[];begin=time.time();termination='time horizon';max_cfl=0.
 i=0
 while True:
  z=rhs(g,a,nu,form);exact=a0*np.exp(-nu*2*m*m*t) if case=='beltrami' else None
  rec=audit(g,a,nu,form,t,E0,Z0,ledger,exact=exact,first=z,steps=steps)
  if i==0 or t>=i*sample-1e-12 or t>=T-1e-12 or rec['Eratio']>1.05:
   rows.append(rec);i=max(i+1,int(np.floor(t/sample+1e-8))+1)
   if rec['Eratio']>10 or rec['Zratio']>200:termination='numerical runaway';break
  if t>=T-1e-12:break
  h=min(dt,T-t) if fixed else min(dt,cfl/max(rec['speed'],1e-12),.6/(nu*max(g.q)),T-t,i*sample-t)
  if h<1e-11:raise RuntimeError('step underflow')
  max_cfl=max(max_cfl,h*rec['speed'])
  a,inc=step(g,a,nu,form,h,z);t+=h;steps+=1;ledger+=inc
  if not np.all(np.isfinite(a)):termination='nonfinite';break
 r=dict(case=case,K=K,N=N,m=m,ic=str(ic),nu=nu,form=form,fixed=fixed,T=T,dt=dt,cfl=cfl,steps=steps,max_cfl=max_cfl,rows=rows,termination=termination,elapsed=time.time()-begin)
 Path(out).write_text(json.dumps(r,separators=(',',':'),allow_nan=False))
 print(Path(out).name,termination,rows[-1]['t'],'E/E0',rows[-1]['Eratio'],'Z/Z0',rows[-1]['Zratio'],'error',rows[-1].get('relative_exact_error'),'max cfl',max_cfl,'elapsed',time.time()-begin,flush=True)
def paired(K,N,ic,nu,T,dt,cfl,sample,out):
 # independent RHS evaluations, same adaptive schedule; no alias on N>=3K+1.
 g=Mesh([N]*3,[1.,1.,1.],limit=np.array([K]*3));a=read_ic(ic,g);b=a.copy();E0,Z0=moments(g,a);t=0.;i=0;steps=0;rows=[];la=np.zeros(4);lb=np.zeros(4);begin=time.time()
 while True:
  ra=rhs(g,a,nu,'rot');rb=rhs(g,b,nu,'adv')
  if t>=i*sample-1e-12 or t>=T-1e-12:
   A=audit(g,a,nu,'rot',t,E0,Z0,la,first=ra,steps=steps);B=audit(g,b,nu,'adv',t,E0,Z0,lb,first=rb,steps=steps)
   rb_same=rhs(g,a,nu,'adv')[0]
   rel=lambda x,y:float(np.sqrt(inner(g,x-y,x-y)/max(inner(g,x,x),1e-300)))
   rows.append(dict(t=t,rot=A,adv=B,field_relative=rel(a,b),same_state_rhs_relative=rel(ra[0],rb_same)))
   i+=1
  if t>=T-1e-12:break
  speed=float(np.max(np.sum(abs(ra[1])*(g.K*g.lens)[:,None,None,None],axis=0)))
  h=min(dt,cfl/max(speed,1e-12),.6/(nu*max(g.q)),T-t,i*sample-t)
  if h<1e-11:raise RuntimeError('underflow paired')
  a,x=step(g,a,nu,'rot',h,ra);b,y=step(g,b,nu,'adv',h,rb);la+=x;lb+=y;t+=h;steps+=1
 Path(out).write_text(json.dumps(dict(K=K,N=N,ic=ic,nu=nu,T=T,dt=dt,cfl=cfl,rows=rows,steps=steps,elapsed=time.time()-begin),separators=(',',':'),allow_nan=False))
 print('paired',N,rows[-1]['t'],rows[-1]['rot']['Zratio'],rows[-1]['field_relative'],max(r['same_state_rhs_relative'] for r in rows),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();sub=p.add_subparsers(dest='cmd',required=True)
 q=sub.add_parser('run');q.add_argument('--K',type=int,required=True);q.add_argument('--N',type=int,required=True);q.add_argument('--case',choices=['beltrami','adversary'],required=True);q.add_argument('--m',type=int,default=6);q.add_argument('--ic',default='');q.add_argument('--nu',type=float,default=1e-5);q.add_argument('--form',choices=['rot','adv','skew'],required=True);q.add_argument('--T',type=float,required=True);q.add_argument('--dt',type=float,default=.005);q.add_argument('--cfl',type=float,default=.55);q.add_argument('--sample',type=float,default=.01);q.add_argument('--out',required=True);q.add_argument('--fixed',action='store_true')
 q=sub.add_parser('paired');q.add_argument('--K',type=int,required=True);q.add_argument('--N',type=int,required=True);q.add_argument('--ic',required=True);q.add_argument('--nu',type=float,default=1e-5);q.add_argument('--T',type=float,required=True);q.add_argument('--dt',type=float,default=.005);q.add_argument('--cfl',type=float,default=.55);q.add_argument('--sample',type=float,default=.01);q.add_argument('--out',required=True)
 a=vars(p.parse_args());cmd=a.pop('cmd');(run if cmd=='run' else paired)(**a)
