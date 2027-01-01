"""Smooth compact swirl in R^3: independent q-kernel and u⊗u-kernel quadrature.
No periodic wrapping, forcing or evolving isolated surrogate. Initial exact
pressure interaction for disjoint smooth finite-energy packets."""
import numpy as np,json
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad
from itertools import product
PI=np.pi
I=np.eye(3)
def f(r):return np.exp(-1/(1-r*r))
def fprime(r):return -2*r/(1-r*r)**2*f(r)
E0=4*PI/3*quad(lambda r:r**4*f(r)**2,0,1,epsabs=1e-13)[0]
def fourth(n,u):
 # contract ∂ijkl (1/|x|) with u_k u_l; omitted 4πr⁵ factor
 z=np.sum(n*u,axis=1);v=np.sum(u*u,axis=1);nn=n[:,:,None]*n[:,None,:];un=u[:,:,None]*n[:,None,:];nu=un.swapaxes(1,2);uu=u[:,:,None]*u[:,None,:]
 return 105*nn*z[:,None,None]**2-15*(I*z[:,None,None]**2+2*(un+nu)*z[:,None,None]+nn*v[:,None,None])+3*(I*v[:,None,None]+2*uu)
def exact(e,d,E):
 n=np.array(d)/np.linalg.norm(d);e=np.array(e,float)
 return -E*fourth(n[None,:],e[None,:])[0]/(4*PI*np.linalg.norm(d)**5)
def run(order,e,d,E):
 x,wx=leggauss(order);r=(x+1)/2;wr=wx/2;mu,wmu=leggauss(order);ph=np.arange(2*order)*PI/order
 rr,mm,pp=np.meshgrid(r,mu,ph,indexing='ij')
 pos=np.stack([rr*np.sqrt(1-mm**2)*np.cos(pp),rr*np.sqrt(1-mm**2)*np.sin(pp),rr*mm],axis=-1).reshape(-1,3)
 wt=(wr[:,None,None]*wmu[None,:,None]*np.ones(2*order)[None,None]*PI/order*rr**2).ravel()
 rr=rr.ravel();e=np.asarray(e,float);d=np.asarray(d,float)
 amp=np.sqrt(E/E0);u=amp*f(rr)[:,None]*np.cross(e,pos);q=amp**2*(-2*f(rr)**2-2*f(rr)*fprime(rr)/rr*(rr*rr-(pos@e)**2))
 y=d+pos;dist=np.linalg.norm(y,axis=1);n=-y/dist[:,None];nn=n[:,:,None]*n[:,None,:]
 Hq=np.sum((3*nn-I)*(q*wt/(4*PI*dist**3))[:,None,None],axis=0)
 Hu=np.sum(fourth(n,u)*(wt/(4*PI*dist**5))[:,None,None],axis=0)
 H=exact(e,d,E);return dict(order=order,e=e.tolist(),d=d.tolist(),E=E,H=H.tolist(),Hq=Hq.tolist(),Hu=Hu.tolist(),err_q=float(np.max(abs(H-Hq))),err_u=float(np.max(abs(H-Hu))),mean_q=float(np.sum(q*wt)),energy=float(np.sum(np.sum(u*u,axis=1)*wt)/2),core_Pdot=float(-1.6-4*H[2,2]))
rows=[]
for d in [3.,4.,8.]:
 for e,pos in [([0,0,1],[0,0,d]),([1,0,0],[d,0,0]),([0,0,1],[d,0,0])]:
  for order in [20,32,64]:
   a=run(order,e,pos,60);rows.append(a);print(d,e,pos[0],order,a['err_q'],a['err_u'],a['core_Pdot'])
assert max(r['err_q'] for r in rows if r['order']==64)<1e-9
assert max(r['err_u'] for r in rows if r['order']==64)<1e-9
open('r3_swirl.json','w').write(json.dumps(dict(profile='exp(-1/(1-r^2)) for r<1, else 0',E0=E0,rows=rows),indent=2))
