import numpy as np
from scipy.fft import fftn, ifftn, next_fast_len
from scipy.integrate import cumulative_trapezoid
import json,sys
A=.2; nu=.08; sig=np.array([1.,1.,1.5]); centers=np.array([[0,0,0],[1,0,0],[0,1,1.]])
C=(2*np.pi)**-1.5; es=np.eye(3)
def run(m,dk,dt,T=2.4):
 n=2*m+1; pad=next_fast_len(2*n-1); shape=(n,)*3; ps=(pad,)*3; sl=(slice(m,m+n),)*3
 z=np.arange(-m,m+1)*dk; k=np.stack(np.meshgrid(z,z,z,indexing='ij'),axis=-1); r2=np.sum(k*k,axis=-1); r=np.sqrt(r2); inv=np.divide(1,r2,out=np.zeros_like(r2),where=r2>0); ri=np.sqrt(inv)
 def dot(a,b):return np.sum(a*b,axis=-1)
 def proj(a):return a-k*(dot(k,a)*inv)[...,None]
 def H(t):
  out=np.zeros((*shape,3),complex)
  for i in range(3):out+=1j*A*C*sig[i]**3*np.cross(k,es[i])*np.exp(-(.5*sig[i]**2+nu*t)*r2-1j*dot(k,centers[i]))[...,None]
  return out
 def source(s):
  b=sig**2+2*nu*s; g=np.zeros((*shape,3),complex)
  for i in range(3):
   for j in range(3):
    L=b[i]+b[j]; beta=b[i]/L; d=(centers[i]-centers[j])/L; v=1/L; B=b[i]*b[j]/L; c=(b[j]*centers[i]+b[i]*centers[j])/L
    a=A*A*sig[i]**3*sig[j]**3*L**-1.5*np.exp(-np.sum((centers[i]-centers[j])**2)/(2*L)); zz=-1j*d
    poly=dot(k,np.cross(zz,es[i]))[...,None]*np.cross(beta*k-zz,es[j])-v*np.cross(np.cross(es[i],k),es[j])
    g+=C*a*poly*np.exp(-B*r2/2-1j*dot(k,c))[...,None]
  return 1j*proj(g)
 def fftv(a):return [fftn(a[...,i],s=ps,workers=2) for i in range(3)]
 def diff(a,b):
  fa,fb=fftv(a),fftv(b); o=np.zeros((*shape,3),complex)
  for i in range(3):
   for j in range(i,3):
    st=ifftn(fa[i]*fb[j]+fb[i]*fa[j]+fb[i]*fb[j],workers=2)[sl]*dk**3
    o[...,i]+=st*k[...,j]
    if i!=j:o[...,j]+=st*k[...,i]
  return -1j*proj(o)
 def norm(a,j):return float(dk**3*np.sum(np.linalg.norm(a,axis=-1)*{-1:ri,0:1,1:r}[j]))

 from numpy.polynomial.legendre import leggauss
 nstep=round(T/dt); dt=T/nstep; xnodes=np.array([0.,1/3,2/3,1.]); xx,ww=leggauss(12)
 W=[]
 for x in xnodes[1:]:
  q=(xx+1)*x/2; weights=ww*x*dt/2; lag=np.ones((4,len(q)))
  for i in range(4):
   for j in range(4):
    if i!=j:lag[i]*=(q-xnodes[j])/(xnodes[i]-xnodes[j])
  heat=np.exp(-nu*dt*(x-q)[:,None,None,None]*r2)
  W.append(np.einsum('ij,j,jxyz->ixyz',lag,weights,heat,optimize=True)[...,None])
 ee=[np.exp(-nu*dt*x*r2)[...,None] for x in xnodes[1:]]
 a=nu-.385*.0015-.0001
 bins=np.linspace(0,r.max()+1e-8,161); ids=np.minimum(np.searchsorted(bins,r,side='right')-1,159)
 def gu(p):
  mass=np.bincount(ids.ravel(),weights=(np.linalg.norm(p,axis=-1)*dk**3).ravel(),minlength=160); M=mass.sum(); edges=np.linspace(0,1.09*M/(2*a),129); l,h=edges[:-1],edges[1:]
  rho=np.minimum(1,np.minimum(l[:,None]/bins[1:][None,:],bins[:-1][None,:]/np.maximum(h[:,None],1e-100)))
  L=np.sum(mass[None,:]/np.sqrt(1+rho*rho),axis=1); rr=np.minimum(np.maximum(L/(2*a),l),h)
  return float(max(np.max(rr*L-a*rr*rr),0))
 def bern(vals):
  u,v,w,z=vals; return [u,-5*u/6+3*v-1.5*w+z/3,u/3-1.5*v+3*w-5*z/6,z]
 d1=np.zeros((*shape,3),complex); d2=np.zeros_like(d1); h0=H(0); f0=np.zeros_like(d1); s10=source(0); s20=f0
 gf=ff=0.; records=[]
 for i in range(nstep):
  times=(i+xnodes)*dt; hs=[h0]+[H(t) for t in times[1:]]; s1=[s10]+[source(t) for t in times[1:]]; st=np.stack(s1)
  d1s=[d1]+[ee[j]*d1+np.sum(W[j]*st,axis=0) for j in range(3)]; s2=[s20]+[diff(h,d) for h,d in zip(hs[1:],d1s[1:])]; st=np.stack(s2)
  d2s=[d2]+[ee[j]*d2+np.sum(W[j]*st,axis=0) for j in range(3)]; p1s=[h+d for h,d in zip(hs,d1s)]; p2s=[p+d for p,d in zip(p1s,d2s)]; fs=[f0]+[diff(p,d) for p,d in zip(p1s[1:],d2s[1:])]
  gi=dt/4*sum(gu(q) for q in bern(p2s)); fi=dt/4*sum(norm(q,-1) for q in bern(fs)); gf+=gi;ff+=fi
  d1,d2,h0,f0,s10,s20=d1s[-1],d2s[-1],hs[-1],fs[-1],s1[-1],s2[-1]
  records.append(dict(t=float(times[-1]),Gamma_positive_sum=gi,F_positive_sum=fi,Y=norm(p2s[-1],-1),D2=norm(d2,0),M1=norm(p1s[-1],0)))
  if (i+1)%20==0:print('panel',i+1,'/',nstep,'Gamma',gf,'F',ff,flush=True)
 out=dict(N=n,dk=dk,dt=dt,T=T,Gamma_positive_sum=gf,F_positive_sum=ff,Y=records[-1]['Y'],max_M1=max(r['M1'] for r in records),max_D2=max(r['D2'] for r in records),rows=records,qualification='Floating-point pilot. Spatial quadrature, arithmetic and continuum reconstruction not certified.')
 print({k:v for k,v in out.items() if k!='rows'},flush=True);return out
if __name__=='__main__':
 m,dk,dt=map(float,sys.argv[1:]);o=run(int(m),dk,dt);open(f'/mnt/data/exit65_bernstein_{int(m)}.json','w').write(json.dumps(o,indent=2))
