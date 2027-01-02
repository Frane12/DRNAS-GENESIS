"""One K5 flow, stratified fixed material zones and same-time Miller ledger.
Full D_t^2 w via direct Galerkin velocity RHS. Separate continuum H and visc
channels; residual labeled, never silently attributed to physical pressure."""
from tube import interp,embed,sym
from miller import Mesh,BASE
import numpy as np
from scipy import fft
from scipy.linalg import eigh
from scipy.stats import qmc
from pathlib import Path
import sys,json,time
def init(g):
 m=json.loads(str(np.load(BASE/'opt09.npz')['meta']));center=np.array(m['marker'])
 def sobol(d,seed):return qmc.Sobol(3,scramble=True,seed=seed).random_base2(d)
 c=.8*(sobol(10,11)-.5)
 shell=2.4*(sobol(12,12)-.5);shell=shell[np.max(abs(shell),axis=1)>.4][:2048]
 outer=2*np.pi*(sobol(13,13)-.5);outer=outer[np.max(abs(outer),axis=1)>1.2][:4096]
 x=np.concatenate([c,shell,outer])+center
 labels=np.repeat(np.arange(3),[len(c),len(shell),len(outer)])
 vol=np.array([.8**3,2.4**3-.8**3,(2*np.pi)**3-2.4**3])/(2*np.pi)**3
 weights=np.concatenate([np.full(len(a),v/len(a)) for a,v in zip([c,shell,outer],vol)])
 return g.init(),x,labels,weights,vol
def jets(g,gp,a,x,nu):
 ut=g.rhs(a,nu);w=g.curl(a);wt=g.curl(ut);v=g.real(a);dv=g.real(ut);ww=g.real(w);dww=g.real(wt)
 rot_t=g.hat(np.cross(dv,ww,axisa=0,axisb=0,axisc=0)+np.cross(v,dww,axisa=0,axisb=0,axisc=0))
 utt=g.project(rot_t)-nu*g.k2*ut;wtt=g.curl(utt)
 aa,at,wa,wat,watt=[embed(z,g,gp) for z in [a,ut,w,wt,wtt]]
 u=gp.real(aa);upd=gp.real(at);omega=gp.real(wa);omega_t=gp.real(wat);beta=gp.real(watt)
 Ugrad=np.stack([gp.real(1j*gp.k[j]*aa) for j in range(3)],axis=1)
 S=(Ugrad+Ugrad.swapaxes(0,1))/2
 acc=upd+np.einsum('ij...,j...->i...',Ugrad,u)
 grad=np.stack([gp.real(1j*gp.k[j]*wa) for j in range(3)],axis=1)
 alpha=omega_t+np.einsum('ij...,j...->i...',grad,u)
 beta+=np.einsum('ij...,j...->i...',grad,acc)
 for j in range(3):
  beta+=2*u[j]*gp.real(1j*gp.k[j]*wat)
  for k in range(j,3):beta+=(1 if j==k else 2)*u[j]*u[k]*gp.real(-gp.k[j]*gp.k[k]*wa)
 q=gp.hat(np.einsum('ij...,ji...->...',Ugrad,Ugrad))
 bh=np.zeros_like(omega)
 for i in range(3):
  for j in range(i,3):
   h=gp.real(-gp.k[i]*gp.k[j]*gp.inv*q)
   bh[i]-=h*omega[j]
   if i!=j:bh[j]-=h*omega[i]
 lapw=gp.real(-gp.k2*wa);lapA=np.stack([gp.real(-gp.k2*1j*gp.k[j]*aa) for j in range(3)],axis=1);lapS=(lapA+lapA.swapaxes(0,1))/2
 bv=nu*(np.einsum('ij...,j...->i...',lapS,omega)+np.einsum('ij...,j...->i...',S,lapw)+gp.real(-gp.k2*wat))
 for j in range(3):bv+=nu*u[j]*gp.real(-gp.k2*1j*gp.k[j]*wa)
 return [interp(gp,z,x) for z in [omega,alpha,beta,bh,bv]]
def measure(jets,p):
 w,a,b,bh,bv=jets
 p=p/p.sum()
 def M(x,y):return sym((x.T*p)@y)
 G=M(w,w)/2;B=M(w,a);Bp=M(a,a)+M(w,b)
 terms=[M(a,a),M(w,bh),M(w,bv),M(w,b-bh-bv)]
 r,ns=eigh(B,G);n=ns[:,-1];Q=sym(Bp-B@np.linalg.solve(G,B));s=eigh(Q,G,eigvals_only=True)
 gg,axes=np.linalg.eigh(G);local=axes.T@B@axes;sl=np.diag(local)
 rho=None
 if max(sl)<0:
  T=(local-np.diag(sl))/np.sqrt((-sl[:,None])*(-sl[None,:]));rho=float(np.linalg.eigvalsh(T)[-1])
 return dict(G=G.tolist(),B=B.tolist(),Bprime=Bp.tolist(),M=float(np.trace(G)),r=float(r[-1]),beta=float(np.linalg.eigvalsh(B)[-1]),slopes=sl.tolist(),rho=rho,rprime=float(n@Q@n),curvature=s.tolist(),direction_terms=[float(n@z@n) for z in terms]+[-float(n@B@np.linalg.solve(G,B)@n)],closure=float(np.linalg.norm(Bp-sum(terms))),positive_fraction=float(np.sum(p*(np.sum(w*a,axis=1)>0))))
def run(N,dt,end,nu,out):
 g=Mesh(N);gp=Mesh(fft.next_fast_len(4*g.K+1,real=True));a,x,labels,p,vol=init(g);t=0;rows=[];sample=.025;nextt=0;start=time.monotonic()
 def f(a,x):return g.rhs(a,nu),interp(g,g.real(a),x)
 while True:
  if t+1e-10>=nextt:
   w=jets(g,gp,a,x,nu);zones={'all':measure(w,p)}
   for i,key in enumerate(['core','near','outer']):zones[key]=measure([v[labels==i] for v in w],p[labels==i])
   E=g.inner(g.curl(a),g.curl(a))/2;d=dict(t=t,E=E,K=g.inner(a,a)/2,zones=zones,
       partition_G_error=float(np.linalg.norm(np.array(zones['all']['G'])-sum(v*np.array(zones[k]['G']) for v,k in zip(vol,['core','near','outer'])))))
   rows.append(d);Path(out).write_text(json.dumps(dict(N=N,pad=gp.N,dt=dt,nu=nu,volume_weights=vol.tolist(),counts=np.bincount(labels).tolist(),rows=rows),separators=(',',':')))
   if len(rows)%5==1:print(N,t,E/rows[0]['E'],[round(zones[k]['r'],5) for k in ['core','near','outer']],round(time.monotonic()-start,1),flush=True)
   nextt+=sample
  if t>=end-1e-10:break
  h=min(dt,end-t);ka,kx=f(a,x);la,lx=f(a+h*ka/2,x+h*kx/2);ma,mx=f(a+h*la/2,x+h*lx/2);na,nx=f(a+h*ma,x+h*mx);a+=h*(ka+2*la+2*ma+na)/6;x+=h*(kx+2*lx+2*mx+nx)/6;t+=h
if __name__=='__main__':run(int(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]),sys.argv[5])
