"""Signed material/spectral reopening of the same K5 trajectory.
All retained Fourier modes partitioned into four radial bands, no band evolution
in isolation. Derivatives evaluated on >4K padded grids at same labels.
"""
from joint import init,measure
from tube import interp,embed,sym
from miller import Mesh,BASE
import numpy as np
from scipy import fft
from scipy.linalg import eigh
from pathlib import Path
import sys,json,time,os
BANDS=['0-5','5-8','8-15','15+']
def sample(g,gp,z,x,mask=None):
 if mask is not None:z=z*mask
 return interp(gp,gp.real(embed(z,g,gp)),x)
def sample_jet(g,gp,a,x,nu,labels,p,vol):
 ut=g.rhs(a,nu);w=g.curl(a);wt=g.curl(ut)
 v=g.real(a);dv=g.real(ut);ww=g.real(w);dww=g.real(wt)
 rth=g.hat(np.cross(dv,ww,axisa=0,axisb=0,axisc=0)+np.cross(v,dww,axisa=0,axisb=0,axisc=0))
 utt=g.project(rth)-nu*g.k2*ut;wtt=g.curl(utt)
 up=sample(g,gp,a,x);utp=sample(g,gp,ut,x)
 A=np.stack([sample(g,gp,1j*g.k[j]*a,x) for j in range(3)],axis=2)
 acc=utp+np.einsum('pij,pj->pi',A,up)
 # Full source fields on the original alias-free velocity quadrature.
 ag=np.stack([g.real(1j*g.k[j]*a) for j in range(3)],axis=1)
 wg=np.stack([g.real(1j*g.k[j]*w) for j in range(3)],axis=1)
 st=g.hat(np.einsum('ij...,j...->i...',.5*(ag+ag.swapaxes(0,1)),ww))*g.mask
 adv=g.hat(np.einsum('ij...,j...->i...',wg,v))*g.mask
 # Exact retained vorticity RHS identity to roundoff.
 expected=st-adv-nu*g.k2*w
 rhs_error=g.inner(wt-expected,wt-expected)**.5
 masks=[(g.kr<5)&g.mask,(g.kr>=5)&(g.kr<8)&g.mask,(g.kr>=8)&(g.kr<15)&g.mask,(g.kr>=15)&g.mask]
 W=[];Alpha=[];Beta=[];Stretch=[];Transport=[];Visc=[]
 def physical_jet(mask):
   wb=sample(g,gp,w,x,mask);wp=sample(g,gp,wt,x,mask);wpp=sample(g,gp,wtt,x,mask)
   grad=np.stack([sample(g,gp,1j*g.k[j]*w,x,mask) for j in range(3)],axis=2)
   conv=np.einsum('pij,pj->pi',grad,up)
   alpha=wp+conv
   beta=wpp+np.einsum('pij,pj->pi',grad,acc)
   for j in range(3):
    beta+=2*up[:,j,None]*sample(g,gp,1j*g.k[j]*wt,x,mask)
    for k in range(j,3):beta+=(1 if j==k else 2)*(up[:,j]*up[:,k])[:,None]*sample(g,gp,-g.k[j]*g.k[k]*w,x,mask)
   return wb,alpha,beta,conv
 for mask in masks:
   wb,alpha,beta,conv=physical_jet(mask);W.append(wb);Alpha.append(alpha);Beta.append(beta)
   Stretch.append(sample(g,gp,st,x,mask));Transport.append(conv-sample(g,gp,adv,x,mask));Visc.append(sample(g,gp,-nu*g.k2*w,x,mask))
 W=np.array(W);Alpha=np.array(Alpha);Beta=np.array(Beta);Stretch=np.array(Stretch);Transport=np.array(Transport);Visc=np.array(Visc)
 # Independent unsplit jet, not merely sum of groups.
 wf,af,bf,_=physical_jet(g.mask)
 partition_err=[np.max(abs(z.sum(axis=0)-ref)) for z,ref in [(W,wf),(Alpha,af),(Beta,bf)]]
 alpha_error=np.max(abs(Alpha-Stretch-Transport-Visc))
 def zone(sel):
   weights=p[sel];weights/=weights.sum();wb=W[:,sel];ab=Alpha[:,sel];bb=Beta[:,sel];ss=Stretch[:,sel];tt=Transport[:,sel];vv=Visc[:,sel]
   wt=wf[sel];at=af[sel];bt=bf[sel]
   def M(a,b):return sym((a.T*weights)@b)
   G=M(wt,wt)/2;B=M(wt,at);Bp=M(at,at)+M(wt,bt);r,ns=eigh(B,G);n=ns[:,-1];J=sym(Bp-B@np.linalg.solve(G,B));kap=eigh(J,G,eigvals_only=True)[-1]
   Bparts=np.array([M(wt,x) for x in ab]);wdir=wt@n;adir=at@n
   partG=np.array([.5*M(wt,x) for x in wb])
   storage=np.array([n@v@n for v in partG])
   source=np.array([[float(n@M(wt,x)@n) for x in aa] for aa in [ss,tt,vv]])
   rate=np.array([n@z@n for z in Bparts])
   # All cross terms assigned once to signed recipient bands.
   aa=np.array([np.sum(weights*adir*(x@n)) for x in ab])
   wb2=np.array([np.sum(weights*wdir*(x@n)) for x in bb])
   metric=np.array([-n@x@np.linalg.solve(G,B)@n for x in Bparts])
   rprime=aa+wb2+metric
   Gpair=np.array([[M(x,y)/2 for y in wb] for x in wb])
   Apair=np.array([[M(x,y) for y in ab] for x in ab])
   # Direct time derivative sign to verify finite interval in later quadrature.
   return dict(M=float(np.trace(G)),G=G.tolist(),B=B.tolist(),Bprime=Bp.tolist(),r=float(r[-1]),rprime=float(n@J@n),kap=float(kap),n=n.tolist(),storage=storage.tolist(),rate=rate.tolist(),rate_sources=source.tolist(),acc_a=aa.tolist(),acc_wb=wb2.tolist(),metric=metric.tolist(),rprime_parts=rprime.tolist(),G_pair=Gpair.tolist(),A_pair=Apair.tolist(),closure=[float(np.linalg.norm(partG.sum(axis=0)-G)),float(abs(rate.sum()-r[-1])),float(np.max(abs(source.sum(axis=0)-rate))),float(abs(rprime.sum()-n@J@n))])
 zones={'all':zone(np.ones(len(x),bool))}
 for i,key in enumerate(['core','near','outer']):zones[key]=zone(labels==i)
 # full fine receiver production, its own self term, and direct net actual nonlinear transfer.
 nonlinear=g.project(g.rot(a));sp=[]
 for mask in masks:
  v=a*mask;P=g.inner(v*g.k2,g.project(g.rot(v)));recv=g.inner(v*g.k2,nonlinear)
  sp.append(dict(E=g.inner(v*g.kr,v*g.kr)/2,P=P,X=recv-P,visc=-nu*g.inner(v*g.k2,v*g.k2)))
 return dict(zones=zones,spectral=sp,jet_partition=partition_err,alpha_split=float(alpha_error),rhs_error=float(rhs_error))
def run(N,dt,end,nu,out):
 g=Mesh(N);gp=Mesh(fft.next_fast_len(4*g.K+1,real=True));a,x,labels,p,vol=init(g);t=0;rows=[];target=[.15,.175,.2,.225,.25,.275,.3,.325,.35,.375,.4,.45,.5];target=[float(v) for v in os.environ['BAND_TIMES'].split(',')] if os.environ.get('BAND_TIMES') else target;target=[v for v in target if v<=end+1e-10];idx=0;start=time.monotonic()
 def f(a,x):return g.rhs(a,nu),interp(g,g.real(a),x)
 while True:
  if idx<len(target) and t+1e-10>=target[idx]:
   z=sample_jet(g,gp,a,x,nu,labels,p,vol);z.update(t=t,E=g.inner(g.curl(a),g.curl(a))/2,K=g.inner(a,a)/2,tailD=g.inner(a*g.k2*(np.max(abs(g.k),axis=0)>.8*g.K),a*g.k2)/g.inner(a*g.k2,a*g.k2));rows.append(z);idx+=1
   Path(out).write_text(json.dumps(dict(N=N,pad=gp.N,dt=dt,nu=nu,volume_weights=vol.tolist(),counts=np.bincount(labels).tolist(),rows=rows),separators=(',',':')))
   print(N,round(t,4),round(z['zones']['core']['r'],5),np.round(z['zones']['core']['rprime_parts'],3).tolist(),round(time.monotonic()-start,1),flush=True)
  if t>=end-1e-10:break
  h=min(dt,end-t);ka,kx=f(a,x);la,lx=f(a+h*ka/2,x+h*kx/2);ma,mx=f(a+h*la/2,x+h*lx/2);na,nx=f(a+h*ma,x+h*mx);a+=h*(ka+2*la+2*ma+na)/6;x+=h*(kx+2*lx+2*mx+nx)/6;t+=h
if __name__=='__main__':run(int(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]),sys.argv[5])
