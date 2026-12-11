import numpy as np
from scipy.fft import rfftn,irfftn,fftfreq,rfftfreq
from scipy.ndimage import map_coordinates
import json,sys
from pathlib import Path

def run(nx,dt,seed=24,T=4.,nu=.03):
 n=(nx,nx//2,nx//2); L=np.array([16.,8.,8.]); dx=L[0]/nx; vol=np.prod(L); ax=(-3,-2,-1)
 k=np.array(np.meshgrid(*[2*np.pi*(rfftfreq(N,l/N) if j==2 else fftfreq(N,l/N)) for j,(N,l) in enumerate(zip(n,L))],indexing='ij')); k2=np.sum(k*k,axis=0); ik=np.divide(1.,k2,out=np.zeros_like(k2),where=k2>0)
 mask=np.logical_and.reduce([abs(k[j])<2*np.pi/L[j]*n[j]/3 for j in range(3)])
 def F(a):return rfftn(a,axes=ax,workers=2)
 def inv(a):return irfftn(a,s=n,axes=ax,workers=2)
 def cross(a,b):return np.array([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
 def proj(a):return (a-k*np.sum(k*a,axis=0)*ik)*mask
 s=.85;c=(3.,4.,4.);phi=1.4*(2*np.pi)**1.5*s**3/vol*np.prod(n)*np.exp(-s*s*k2/2-1j*sum(ki*ci for ki,ci in zip(k,c)))
 v=proj(1j*cross(k,np.array([0,0,1]))*phi)
 sn=(seed,seed//2,seed//2); pos=np.array(np.meshgrid(*[(np.arange(m)+.5)*l/m for m,l in zip(sn,L)],indexing='ij')).reshape(3,-1); groups=np.floor(np.abs((pos[0]-3+8)%16-8)).astype(int); weight=vol/pos.shape[1]
 def interp(w,p):return np.array([map_coordinates(z,p/dx,order=3,mode='grid-wrap') for z in w])
 def rhs(a,p):
  w=inv(a);N=F(cross(w,inv(1j*cross(k,a))));return proj(N)-nu*k2*a,interp(w,p)
 def aggregate(f):return np.bincount(groups,weights=f,minlength=8)*weight
 def diag(a,p,t):
  w=inv(a); N=F(cross(w,inv(1j*cross(k,a)))); e=.5*np.sum(w*w,axis=0)
  pressure=inv(-1j*np.sum(k*N,axis=0)*ik)-e; ph=F(pressure)
  gradp=inv(1j*k*ph);lap=inv(-k2*a)
  u=interp(w,p); gp=interp(gradp,p); lu=interp(lap,p)
  grads=[interp(inv(1j*k[j]*a),p) for j in range(3)]
  diss=nu*sum(np.sum(g*g,axis=0) for g in grads)
  pw=-np.sum(u*gp,axis=0); visc=nu*np.sum(u*lu,axis=0); energy=.5*np.sum(u*u,axis=0)
  return dict(t=t,E=aggregate(energy).tolist(),pressure=aggregate(pw).tolist(),viscous_work=aggregate(visc).tolist(),diss=aggregate(diss).tolist(),viscous_flux=aggregate(visc+diss).tolist(),gridE=float(e.mean()*vol),gridD=float(nu*sum(np.mean(np.sum(inv(1j*k[j]*a)**2,axis=0)) for j in range(3))*vol),centroid_x=(np.bincount(groups,weights=p[0],minlength=8)/np.bincount(groups)).tolist())
 rows=[diag(v,pos,0.)];steps=round(T/dt);dt=T/steps;stride=max(1,round(.1/dt))
 for i in range(steps):
  a,pa=rhs(v,pos);b,pb=rhs(v+dt*a/2,pos+dt*pa/2);c,pc=rhs(v+dt*b/2,pos+dt*pb/2);d,pd=rhs(v+dt*c,pos+dt*pc)
  v=proj(v+dt*(a+2*b+2*c+d)/6);pos+=dt*(pa+2*pb+2*pc+pd)/6
  if (i+1)%stride==0 or i+1==steps:rows.append(diag(v,pos,(i+1)*dt))
 result=dict(nx=nx,shape=n,dt=dt,T=T,seed=sn,particles=pos.shape[1],nu=nu,rows=rows)
 Path(__file__).with_name(f'run_{nx}_{dt}_{seed}_nu{nu}_T{T}.json').write_text(json.dumps(result,indent=2));return result
if __name__=='__main__':run(int(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]),float(sys.argv[5]) if len(sys.argv)>5 else 8.,float(sys.argv[4]) if len(sys.argv)>4 else .03)
