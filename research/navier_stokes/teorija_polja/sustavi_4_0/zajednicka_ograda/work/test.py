import os, sys, json, time, argparse, itertools, zipfile, hashlib
import numpy as np
from scipy import fft
from scipy.optimize import brentq
from pathlib import Path
TRAP=np.trapezoid
class Model:
 def __init__(self,n,nu):
  self.n=n; self.nu=nu; self.shape=(n,n,n); self.axes=(-3,-2,-1)
  a=fft.fftfreq(n,1/n); b=fft.rfftfreq(n,1/n)
  self.k=np.array(np.broadcast_arrays(a[:,None,None],a[None,:,None],b[None,None,:]))
  self.l=np.sum(self.k**2,axis=0); self.cut=(n-1)//3
  self.mask=(np.max(abs(self.k),axis=0)<=self.cut)&(self.l>0)
  self.iL=np.divide(1,self.l,out=np.zeros_like(self.l),where=self.l>0)
  self.weight=np.ones_like(self.l)*2; self.weight[:,:,0]=1; self.weight[:,:,-1]=1
  self.rad=np.sqrt(self.l); self.bins=np.ceil(self.rad-1e-10).astype(int); self.nb=int(self.bins.max())+1
  self.workers=int(os.environ.get('FFT_WORKERS','2'))
 def fft(self,x): return fft.rfftn(x,axes=self.axes,norm='forward',workers=self.workers)
 def ifft(self,x): return fft.irfftn(x,s=self.shape,axes=self.axes,norm='forward',workers=self.workers)
 def proj(self,u): return (u-self.k*np.sum(self.k*u,axis=0)*self.iL)*self.mask
 def cross(self,a,b): return np.stack((a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]))
 def omega(self,u): return 1j*self.cross(self.k,u)
 def binsum(self,x): return np.bincount(self.bins.ravel(),weights=(self.weight*x).ravel(),minlength=self.nb)
 def norm(self,u): return np.sum(self.weight*np.sum(abs(u)**2,axis=0))
 def z(self,u): return np.sum(self.weight*self.l*np.sum(abs(u)**2,axis=0))
 def modes(self,u): return np.sum(abs(u)**2,axis=0)
 def dot(self,a,b): return np.sum((a.conj()*b).real,axis=0)
 def nonlinear(self,u):
  x=self.ifft(u); w=self.ifft(self.omega(u)); g=self.fft(self.cross(x,w))*self.mask
  N=self.proj(g); return N,g,x
 def diag(self,u):
  N,g,x=self.nonlinear(u); f=N-self.nu*self.l*u; r=N-2*self.nu*self.l*u
  mass=self.modes(u); Z=self.binsum(self.l*mass); U=self.binsum(mass)
  Zp=self.binsum(2*self.l*self.dot(f,u)); A=self.binsum(self.modes(r)); B=self.binsum(self.modes(N)); Y=self.binsum(-self.dot(r,u))
  # physical p = modified rotational pressure minus kinetic pressure
  p=-1j*np.sum(self.k*g,axis=0)*self.iL-self.fft(np.sum(x*x,axis=0)/2)*self.mask
  pressure=np.sqrt(np.sum(self.weight*abs(p)**2)); df=np.sqrt(np.sum(self.weight*abs(np.sum(self.k*u,axis=0))**2))
  energy_err=abs(np.sum(self.weight*self.dot(u,N)))
  identity=np.max(abs(B-A-2*self.nu*Zp))
  tail=self.z(u*(np.max(abs(self.k),axis=0)>=.8*self.cut))/max(Z.sum(),1e-300)
  return f, np.stack((Z,U,Zp,A,B,Y)), [pressure,df,energy_err,identity,tail],p
 def rhs(self,u):
  N,_,_=self.nonlinear(u); return N-self.nu*self.l*u
 def step(self,u,dt,f):
  b=self.rhs(u+dt*f/2); c=self.rhs(u+dt*b/2); d=self.rhs(u+dt*c)
  return self.proj(u+dt*(f+2*b+2*c+d)/6)
 def init(self,case):
  n=self.n; q=np.arange(n)*2*np.pi/n; x,y,z=np.meshgrid(q,q,q,indexing='ij')
  if case=='shear': a=[np.sin(y)+.12*np.cos(z),.12*np.sin(z),np.cos(x)+.12*np.cos(y)]
  elif case=='witness': a=[np.sin(z),np.sin(x),np.cos(y)+np.sin(x)*np.sin(y)]
  elif case=='TG': a=[np.sin(x)*np.cos(y)*np.cos(z),-np.cos(x)*np.sin(y)*np.cos(z),0*z]
  elif case=='mix':
   rng=np.random.default_rng(20261693); a=rng.standard_normal((3,n,n,n)); u=self.proj(self.fft(a)); u*=np.exp(-((self.rad-4)/1.8)**2); return u/np.sqrt(self.norm(u))
  elif case=='lateTG':
   with zipfile.ZipFile('inputs/late_seed.zip') as f:
    o=np.frombuffer(f.read('snap/u_96_2_1024.f64'),dtype='<f8').reshape(3,48,48,48)
   def reflect(o,i):
    for axis in range(3):
     b=np.flip(o,axis=axis)
     if i==2-axis:b=-np.roll(b,-1,axis)
     o=np.concatenate([o,b],axis=axis)
    return o
   V=np.stack([reflect(o[i],i) for i in range(3)]).transpose(0,3,2,1) # z,y,x -> x,y,z
   # Face-to-cell-center shift by Fourier half-cell in component's own direction, then project/interpolate to target mesh.
   K=fft.fftfreq(96,1/96); full=fft.fftn(V,axes=(-3,-2,-1),norm='forward',workers=self.workers)
   for i in range(3):
    sh=[1,1,1]; sh[i]=96; full[i]*=np.exp(-1j*K.reshape(sh)*np.pi/96)
   qidx=(fft.fftfreq(n,1/n).astype(int)%96)
   zidx=fft.rfftfreq(n,1/n).astype(int)
   u=full[:,qidx[:,None,None],qidx[None,:,None],zidx[None,None,:]]
   return self.proj(u)
  return self.proj(self.fft(a))
 def C(self,a,b,T):
  h=np.exp(-self.nu*self.l*T); denom=-np.expm1(-2*self.nu*self.l*T)
  factor=np.divide(2*self.nu*self.l,denom,out=np.zeros_like(self.l),where=denom>0)
  return self.binsum(factor*self.modes(a-h*b)), self.binsum(self.l*self.modes(a-h*b))
 def J(self,a,c,b,D,H):
  lam=self.nu*self.l; T=D+H
  den=-np.expm1(-2*lam*T)
  acoef=np.divide(np.exp(-lam*D)*(-np.expm1(-2*lam*H)),den,out=np.zeros_like(lam),where=den>0)
  bcoef=np.divide(np.exp(-lam*H)*(-np.expm1(-2*lam*D)),den,out=np.zeros_like(lam),where=den>0)
  fac=np.divide(lam,np.tanh(lam*D),out=np.zeros_like(lam),where=lam>0)+np.divide(lam,np.tanh(lam*H),out=np.zeros_like(lam),where=lam>0)
  return self.binsum(fac*self.modes(c-acoef*a-bcoef*b))
 def geom(self,a,b,T):
  w1=self.omega(b); w0=self.omega(a)*np.exp(-self.nu*self.l*T); d=w1-w0
  aa=self.ifft(w1); bb=self.ifft(w0)
  ma=np.sqrt(np.sum(aa**2,axis=0)); mb=np.sqrt(np.sum(bb**2,axis=0))
  G=np.mean(np.maximum(ma-mb,0)**2); O=np.mean(np.maximum(mb-ma,0)**2+2*(ma*mb-np.sum(aa*bb,axis=0)))
  # geometric series sum n>=1 of ||G_heat^n F||^2
  denom=-np.expm1(-2*self.nu*self.l*T)
  tail=np.sum(self.weight*self.modes(d)*np.divide(np.exp(-2*self.nu*self.l*T),denom,out=np.zeros_like(denom),where=denom>0))
  return G,O,tail
 def pressure_check(self,u,p):
  # Independent convective tensor divergence, then Poisson pressure.
  x=self.ifft(u); G=np.zeros_like(u)
  for i in range(3):
   for j in range(3): G[i]+=-1j*self.k[j]*self.fft(x[i]*x[j])*self.mask
  pp=-1j*np.sum(self.k*G,axis=0)*self.iL
  return np.sqrt(np.sum(self.weight*abs(p-pp)**2)), np.sqrt(self.norm(self.proj(G)-self.proj(self.nonlinear(u)[1])))
def main():
 P=argparse.ArgumentParser()
 P.add_argument('case'); P.add_argument('n',type=int); P.add_argument('dt',type=float); P.add_argument('T',type=float); P.add_argument('nu',type=float); args=P.parse_args()
 n,dt,T,nu=args.n,args.dt,args.T,args.nu
 m=Model(n,nu); u=m.init(args.case); f,stats,q,p=m.diag(u)
 Z0=m.z(u); target=2*Z0; hit=[]; times=[0.]; diags=[stats]; checks=[q]; states={0:u.copy()}; event_names={0:'start'}; pp=[m.pressure_check(u,p)]
 t=0.; fixed=list(np.linspace(T/8,T,8)); start=time.time()
 while t<T-1e-12:
  d=min(dt,T-t,fixed[0]-t if fixed else T-t)
  if d<1e-12: fixed.pop(0); continue
  v=m.step(u,d,f); hit_now=False
  if len(hit)<2 and m.z(v)>=target>m.z(u):
   # event root using same integrator from left endpoint
   d=brentq(lambda h:m.z(m.step(u,h,f))-target,0,d,xtol=1e-12)
   v=m.step(u,d,f); hit_now=True
  t+=d; u=v; f,stats,q,p=m.diag(u); times.append(t); diags.append(stats); checks.append(q)
  if hit_now:
   hit.append(len(times)-1); target*=2; states[len(times)-1]=u.copy(); event_names[len(times)-1]='double'+str(len(hit)); pp.append(m.pressure_check(u,p))
   print('hit',len(hit),t,flush=True)
  if fixed and abs(t-fixed[0])<1e-10:
   fixed.pop(0); states[len(times)-1]=u.copy(); event_names.setdefault(len(times)-1,'grid')
  if len(times)%100==0: print(args.case,n,dt,t,'Zratio',m.z(u)/Z0,'seconds',round(time.time()-start,1),flush=True)
 ts=np.array(times); hist=np.array(diags); qc=np.array(checks); ids=sorted(states)
 base=f'{args.case}_{n}_{dt:g}'
 np.savez_compressed('out/'+base+'_fields.npz',times=ts[ids],u=np.array([states[i] for i in ids]),p=np.array([m.diag(states[i])[-1] for i in ids]),n=n,nu=nu,grid_norm='forward rfft xyz',state_index=ids)
 np.savez_compressed('out/'+base+'_history.npz',t=ts,hist=hist,checks=qc)
 rows=[]; windows=[]
 for s,c,b in itertools.combinations(ids,3):
  D=ts[c]-ts[s]; H=ts[b]-ts[c]; L=D+H
  C,Cd=m.C(states[s],states[b],L); C1,_=m.C(states[s],states[c],D); C2,_=m.C(states[c],states[b],H); J=m.J(states[s],states[c],states[b],D,H)
  hh=hist[s:b+1]; tt=ts[s:b+1]
  A=TRAP(hh[:,3],tt,axis=0); N=TRAP(hh[:,4],tt,axis=0)
  # integrate signed band derivative and negative part per actual disjoint band.
  V=2*nu*TRAP(np.maximum(-hh[:,2],0),tt,axis=0)
  Zdiff=hh[-1,0]-hh[0,0]
  e_res=abs((hh[-1,1]-hh[0,1]).sum()+2*nu*TRAP(hh[:,0].sum(axis=1),tt))
  a_res=abs((N-A-2*nu*Zdiff).sum())
  rec=(s==0 and len(hit)==2 and c==hit[0] and b==hit[1])
  if rec or (s==ids[0] and c==ids[len(ids)//2] and b==ids[-1]):
   G,O,tail=m.geom(states[s],states[b],L); geomerr=abs(C.sum()/(2*nu)-(G+O+tail-Zdiff.sum()))
  else: G=O=tail=geomerr=None
  # all contiguous radial M: integer shells with endpoints 0,..., ceil(sqrt(3)K).
  # low B are singleton shells below M, maximize positive correction; alternate dyadic group testing.
  maxshell=int(np.ceil(np.sqrt(3)*m.cut)); ac=A.sum(); ct=C.sum()
  prefix=np.r_[0,np.cumsum(np.maximum(V-C,0))]
  Jprefix=np.r_[0,np.cumsum(J)]
  # alternative lower bound of eq (8), using same disjoint singleton lower bands.
  low8=np.r_[0,np.cumsum(np.exp(-2*nu*(np.arange(len(V))**2)*L)*V)]
  for lo in range(1,maxshell+1):
   for hi in range(lo,maxshell+1):
    j=Jprefix[hi+1]-Jprefix[lo]
    if j<=1e-18*max(ac,1e-300): continue
    excess=prefix[lo]; lhs=ct+excess+j; lhs8=2*nu*Cd.sum()+low8[lo]+j
    rho=j/ac if ac else 0
    # physical W, divided by nu * Z_center: W = avg Y diff + integral psi R² with dimensional factor; dimension Yphys=< -R,u>; mean terms /nu Zc; action integral /nu Zc
    row=[s,c,b,lo,hi,ac,ct,excess,j,lhs,ac-lhs,rho,lhs8]
    rows.append(row)
  windows.append(dict(s=s,c=c,b=b,t=[ts[s],ts[c],ts[b]],record_pair=rec,A=ac,C=ct,Jall=J.sum(),Jerr=float(np.max(abs(J-(C1+C2-C)))),Vsum=V.sum(),Z=[float(hist[i,0].sum()) for i in (s,c,b)],energy_defect=e_res,action_defect=a_res,G=G,O=O,heat_tail=tail,geomerr=geomerr))
 import csv
 with open('out/'+base+'_scan.csv','w') as f:
  w=csv.writer(f); w.writerow('s c b shell_lo shell_hi A C excess J lhs gap rho lhs8'.split()); w.writerows(rows)
 arr=np.array(rows); good=arr[:,5]>0; ratios=arr[good,9]/arr[good,5]; ix=arr[good][np.argmax(ratios)]; jx=arr[good][np.argmax(arr[good,11])]
 recc=[r for r in rows if len(hit)==2 and r[:3]==[0,*hit]]
 def best(aa):
  if not aa:return None
  a=np.array(aa); x=a[np.argmax(a[:,9]/a[:,5])]; y=a[np.argmax(a[:,11])]
  return {'tightest':x.tolist(),'maxrho':y.tolist(),'count':len(aa)}
 result=dict(case=args.case,n=n,dt=dt,T=T,nu=nu,steps=len(ts)-1,Z0=Z0,Zmax=float(hist[:,0].sum(axis=1).max()),Zfinal=float(hist[-1,0].sum()),hits=[ts[i] for i in hit],hit_indices=hit,states={str(i):{'t':ts[i],'kind':event_names[i]} for i in ids},checks=dict(max_pressure=max(qc[:,0]),max_div=max(qc[:,1]),max_N_orth=max(qc[:,2]),max_point_action_identity=max(qc[:,3]),max_tail=max(qc[:,4]),pressure_poisson_error=max(a for a,b in pp),convective_projection_error=max(b for a,b in pp)),count=len(arr),negative_count=int(np.sum(arr[:,10]<-1e-7*arr[:,5])),tightest=ix.tolist(),maxrho=jx.tolist(),record=best(recc),windows=windows,elapsed=time.time()-start)
 with open('out/'+base+'.json','w') as f: json.dump(result,f,indent=2)
 print('DONE',base,'total',len(arr),'negative',result['negative_count'],'tightest',ix[9]/ix[5],'maxrho',jx[11],flush=True)
if __name__=='__main__':main()
