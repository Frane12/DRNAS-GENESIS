"""Independent double-precision evaluation of the complete hash-checked
central state. No authors' Python code is imported or executed.
Pointwise diagnostic only, never an interval certificate."""
import os,json,pathlib,math,collections
import numpy as np
from scipy.special import eval_jacobi,gammaln
from numpy.polynomial import Polynomial as Poly
from functools import lru_cache
ROOT=pathlib.Path(os.environ.get('AB_FIELD','/workspace/scratch/3fc1f87d2b9c/ab_state'))
ix=json.load(open(ROOT/'index.json')); rows=np.load(ROOT/'rows.npy',mmap_mode='r',allow_pickle=False);cols=np.load(ROOT/'cols.npy',mmap_mode='r',allow_pickle=False);values=np.load(ROOT/'values.npy',mmap_mode='r',allow_pickle=False)
beta=float.fromhex(ix['beta_c']);omega=beta/2;L=float.fromhex(ix['L0']);rc=float.fromhex(ix['rc']);m=ix['m']
def dec(v):return float.fromhex(v) if isinstance(v,str) and v.lower().startswith(('0x','-0x')) else float(v)
# Hermite jet shapes + Jacobi bubbles from Appendix B and the authors' basis definition.
@lru_cache(None)
def jets(nl):
 A=np.array([[math.perm(p,d)*e**(p-d) if p>=d else 0 for p in range(2*nl)] for e in (-1,1) for d in range(nl)],float)
 v=np.linalg.inv(A)
 return tuple(Poly(v[:,i]) for i in range(2*nl))
@lru_cache(None)
def raw_basis(spi,z):
 sp=ix['spaces'][spi]
 if sp.get('constant'):
  return (0,np.array([[1.],[0.],[0.],[0.]]))
 br=np.array([dec(x) for x in sp['breaks']]); sc=np.array([dec(x) for x in sp['scales']]); nl,p=sp['nl'],sp['p'];i=int(np.searchsorted(br,z,side='right')-1); assert 0<=i<len(br)-1
 half=(br[i+1]-br[i])/2;u=(z-br[i])/half-1
 polys=jets(nl);num=p-nl-1;out=np.zeros((4,p+nl-1))
 for d in range(4):
  for j in range(nl):
   out[d,j]=polys[j].deriv(d)(u)*(half/sc[i])**j/half**d
   out[d,-nl+j]=polys[nl+j].deriv(d)(u)*(half/sc[i+1])**j/half**d
  weight=Poly([1,0,-1])**nl
  for j in range(num):
   a=2*nl
   lognorm=(2*a+1)*math.log(2)+2*gammaln(j+a+1)-math.log(2*j+2*a+1)-gammaln(j+1)-gammaln(j+2*a+1)
   norm=math.exp(-.5*lognorm)
   ans=0.
   for r in range(d+1):
    if r>j:continue
    dj=math.prod((j+2*a+1+k)/2 for k in range(r))*eval_jacobi(j-r,a+r,a+r,u)
    ans+=math.comb(d,r)*weight.deriv(d-r)(u)*dj
   out[d,nl+j]=ans*norm/half**d
 return i*(p-1),out
@lru_cache(None)
def weighted_basis(spi,z,a,b,radial):
 start,B=raw_basis(spi,z)
 w=(Poly([0,1])**a)*(Poly([1,-1])**b if radial else Poly([1,0,-1])**b)
 out=np.zeros_like(B)
 for d in range(4):
  out[d]=sum(math.comb(d,r)*w.deriv(d-r)(z)*B[r] for r in range(d+1))
 return start,out
def coeff_jet(rr,cc,v,ts,xs,t,x,e0,e1,kx,kq):
 it,Bt=weighted_basis(ts,t,e0,e1,True); ix0,Bx=weighted_basis(xs,x,kx,kq,False)
 sel=(rr>=it)&(rr<it+Bt.shape[1])&(cc>=ix0)&(cc<ix0+Bx.shape[1])
 if not sel.any():return np.zeros((4,4),complex)
 return (Bt[:,rr[sel]-it]*v[sel])@Bx[:,cc[sel]-ix0].T
FLIP={'u_r':1,'pressure':1,'u_theta':-1,'psi':-1,'omega':-1,'swirl':-1}
def radial_transform(J,t,r,w):
 c=t*(1-t);cp=1-2*t
 T0=J[0]; T1=c*J[1];T2=c*cp*J[1]+c*c*J[2]
 T3=c*(cp*cp-2*c)*J[1]+3*c*c*cp*J[2]+c**3*J[3]
 z=r*r/(r*r+rc*rc);K=beta*z;K1=2*beta*z*(1-z);K2=4*beta*(1-2*z)*z*(1-z)
 k0=1j*w*K;k1=1j*w*K1;k2=1j*w*K2
 return np.array([T0,T1+k0*T0,T2+2*k0*T1+(k1+k0*k0)*T0,T3+3*k0*T2+3*(k1+k0*k0)*T1+(k2+3*k0*k1+k0**3)*T0])
def evaluate(points,phases,azimuths):
 # point: spherical radius, eta=cos polar angle (strictly interior)
 pnum=len(points); out=[{} for _ in points]
 for i,sc in enumerate(ix['scalars']):
  j1,j2,name,e0,e1,kx,kq,ts,xs,start,count=sc
  rr=rows[start:start+count].astype(np.int32);cc=cols[start:start+count].astype(np.int32);v=values[start:start+count]
  for l,(r,x) in enumerate(points):
   t=r/(r+L)
   add=coeff_jet(rr,cc,v,ts,xs,t,x,e0,e1,kx,kq)
   dest=out[l].setdefault((j1,j2),{})
   dest[name]=dest.get(name,0)+add
   if j1!=j2 and j1+j2!=0:
    add=coeff_jet(rr,cc,v,ts,xs,t,-x,e0,e1,kx,kq)
    add=FLIP[name]*(-1)**kx*np.conj(add)*np.array([1,-1,1,-1])[None,:]
    dest=out[l].setdefault((j2,j1),{});dest[name]=dest.get(name,0)+add
  if i%500==0:print('scalar',i,'of',len(ix['scalars']),flush=True)
 samples=[]; all_values=[]
 for (r,x),bank in zip(points,out):
  q=1-x*x; sq=math.sqrt(q); t=r/(r+L); Phi=beta/2*math.log1p((r/rc)**2)
  mode=[];keys=[]
  for key,raw in bank.items():
   j1,j2=key;w=j1-j2;k=m*(j1+j2);ik=1j*k
   d={name:radial_transform(J,t,r,w) for name,J in raw.items()}
   zero=np.zeros((4,4),complex)
   dxq=lambda F,a,b:q*F[a,b]-2*b*x*F[a,b-1]-(b*(b-1)*F[a,b-2] if b>1 else 0)
   if k:
    U=d.get('u_r',zero);V=d.get('u_theta',zero)
    W=np.array([[1j/k*(U[a+1,b]+2*U[a,b]-dxq(V,a,b+1)) for b in range(3)] for a in range(3)])
   else:
    psi=d.get('psi',zero)
    U=np.array([[-dxq(psi,a,b+1) for b in range(3)] for a in range(3)])
    V=np.array([[-psi[a+1,b]-2*psi[a,b] for b in range(3)] for a in range(3)])
    W=d.get('swirl',zero)
   # Formula for dxq derivative uses q F_(b+1)-2(b+1)x F_b...
   # U/V/W now stand for actual amplitudes in the scaled spherical frame.
   vel=np.array([U[0,0],V[0,0],W[0,0]])
   DD=np.array([U[1,0],V[1,0],W[1,0]])
   curl=np.array([-dxq(W,0,1)-ik*V[0,0],ik*U[0,0]/q-W[1,0]-W[0,0],V[1,0]+V[0,0]+U[0,1]])
   crx=-dxq(W,0,2)-ik*V[0,1]
   ctD=ik*U[1,0]/q-W[2,0]-W[1,0]
   cpD=V[2,0]+V[1,0]+U[1,1]
   cpx=V[1,1]+V[0,1]+U[0,2]
   c2=np.array([-q*cpx+2*x*curl[2]-ik*curl[1],ik*curl[0]/q-cpD,ctD+crx])/r**2
   p=d.get('pressure',zero)
   gp=np.array([p[1,0],-p[0,1],ik*p[0,0]/q])/r
   # (C.1) Bernoulli pressure, negative physical frequency, radial phase.
   lin=-1j*w*omega*vel+.5*(vel+DD)+c2+gp
   grad=np.array([[U[1,0],-sq*(U[0,1]+V[0,0]),ik*U[0,0]/sq-sq*W[0,0]],
                  [sq*V[1,0],x*V[0,0]+U[0,0]-q*V[0,1],ik*V[0,0]-x*W[0,0]],
                  [sq*W[1,0],x*W[0,0]-q*W[0,1],ik*W[0,0]+U[0,0]+x*V[0,0]]])/r
   scale=np.array([1,sq,sq]);div=np.trace(grad)
   # physical, orthonormal spherical frame; all contributions included.
   mode.append(np.r_[vel*scale,curl*scale/r,lin*scale,grad.ravel(),div,c2*scale,gp*scale]);keys.append((w,k,j1==0 and j2==0))
  mode=np.array(mode);keys=np.array(keys);w,k,zero=keys.T
  ss,phi=np.meshgrid(phases,azimuths,indexing='ij')
  P=np.exp(1j*(w[None,:]*(Phi-ss.ravel()[:,None]*omega)+k[None,:]*phi.ravel()[:,None]))*(2-zero[None,:])
  A=(P@mode).real
  v=A[:,0:3];cr=A[:,3:6];lin=A[:,6:9];grad=A[:,9:18].reshape(-1,3,3);div=A[:,18];c2=A[:,19:22];gp=A[:,22:25]
  residual=lin+np.cross(cr,v)
  cr2=np.stack([grad[:,2,1]-grad[:,1,2],grad[:,0,2]-grad[:,2,0],grad[:,1,0]-grad[:,0,1]],axis=1)
  rho=np.linalg.norm(cr,axis=1);alpha=np.einsum('ni,nij,nj->n',cr,grad,cr)/np.where(rho>0,rho*rho,1)
  result=dict(r=r,eta=x,n_modes=len(mode),samples=len(v),velocity_max=float(np.linalg.norm(v,axis=1).max()),vorticity_max=float(rho.max()),alpha_min=float(alpha.min()),alpha_max=float(alpha.max()),residual_max=float(np.linalg.norm(residual,axis=1).max()),residual_rms=float(np.sqrt((residual**2).sum()/len(v))),div_max=float(abs(div).max()),curl_identity_max=float(abs(cr2-cr).max()),nonlinear_max=float(np.linalg.norm(np.cross(cr,v),axis=1).max()),curlcurl_max=float(np.linalg.norm(c2,axis=1).max()),pressure_grad_max=float(np.linalg.norm(gp,axis=1).max()))
  samples.append(result);all_values.append(A);print(result,flush=True)
 return samples, np.array(all_values)
if __name__=='__main__':
 pts=[(.5,.2),(1.,.55),(3.,.8),(10.,.15),(20.,.25),(42.,.16),(60.,.5),(100.,.3),(200.,.65),(1000.,.8),(10000.,.6),(59000.,.4)]
 phases=np.arange(32)*2*np.pi/omega/32; phi=np.arange(32)*2*np.pi/m/32
 result,A=evaluate(pts,phases,phi);np.save(os.environ['AB_OUT'],A)
