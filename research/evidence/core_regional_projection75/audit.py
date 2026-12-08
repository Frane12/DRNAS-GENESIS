import numpy as np
from scipy import fft
import json
rng=np.random.default_rng(75)
max_identity=max_sum=max_bound=max_interior=0.; worst=None; ntests=0; ratio=0.; max_nonzero=0.
for K in [4,6,9]:
 n=4*K+9; k=np.array(np.broadcast_arrays(fft.fftfreq(n,1/n)[:,None,None],fft.fftfreq(n,1/n)[None,:,None],fft.fftfreq(n,1/n)[None,None,:])); r2=np.sum(k*k,axis=0); rad=np.max(abs(k),axis=0); safe=np.where(r2>0,r2,1); P=rad<=K; P[0,0,0]=False
 # P retains zero mode for vorticity projector; curl nonlinear term has zero mean.
 Pfull=rad<=K; boundary=(rad>K-2)&Pfull
 axes=(-3,-2,-1)
 ft=lambda a:fft.fftn(a,axes=axes)
 ir=lambda a:fft.ifftn(a,axes=axes).real
 curl=lambda a:1j*np.cross(k,a,axisa=0,axisb=0,axisc=0)
 cross=lambda a,b:np.cross(a,b,axisa=0,axisb=0,axisc=0)
 inn=lambda a,b:float(np.mean(np.sum(a*b,axis=0)))
 norm=lambda a:np.sqrt(inn(a,a))
 x=np.arange(n)*2*np.pi/n; X,Y,W=np.broadcast_arrays(x[:,None,None],x[None,:,None],x[None,None,:]); c1=(1+.3*np.cos(X)+.2*np.sin(2*Y))/3; c2=(1+.25*np.cos(W)-.2*np.sin(2*Y))/3; chis=[c1,c2,1-c1-c2]
 chi_der=[(ir(1j*k*ft(c)),ir(-r2*ft(c))) for c in chis]
 for variant in ['interior','full','edge']:
  for rep in range(4):
   U=ft(rng.normal(size=(3,n,n,n))); U=(U-k*np.sum(k*U,axis=0)/safe)*P
   if variant=='interior':U*=rad<=K-2
   if variant=='edge':U*=boundary
   u=ir(U); U/=norm(u); u=ir(U); O=curl(U); w=ir(O); wb=ir(O*boundary)
   B=curl(ft(cross(u,w))); out=ir(B*(~Pfull)); Bg=ir(B*Pfull); nu=.02
   G=ir(1j*k[:,None]*U[None,:]); GW=ir(1j*k[:,None]*O[None,:]); S=(G+G.swapaxes(0,1))/2; stretch=np.einsum('i...,ij...,j...->...',w,S,w); diss=np.sum(GW**2,axis=(0,1)); e=.5*np.sum(w*w,axis=0); wd=Bg+nu*ir(-r2*O)
   rs=[]; sumres=0.
   for c,(dc,lapc) in zip(chis,chi_der):
    zdt=inn(c*w,wd); physical=np.mean(c*(stretch-nu*diss)); j=np.mean(e*(np.sum(u*dc,axis=0)+nu*lapc)); residual=-inn(c*w,out); bound=float(np.max(abs(c))*norm(wb)*norm(out)); error=abs(zdt-physical-j-residual)
    max_identity=max(max_identity,error); max_bound=max(max_bound,abs(residual)-bound); max_nonzero=max(max_nonzero,abs(residual)); rs.append(residual);ntests+=1
    if variant=='interior':max_interior=max(max_interior,abs(residual))
    if bound>1e-10 and abs(residual)/bound>ratio: ratio=abs(residual)/bound;worst=(K,variant,rep,residual,bound)
   max_sum=max(max_sum,abs(sum(rs)))
print(json.dumps(dict(tests=ntests,identity_abs=max_identity,sum_residual_abs=max_sum,bound_violation=max_bound,interior_residual=max_interior,max_actual_residual=max_nonzero,max_ratio=ratio,worst=worst)))
assert ntests==108 and max_identity<1e-10 and max_sum<1e-10 and max_bound<1e-10
assert max_interior<1e-10 and max_nonzero>1e-3
