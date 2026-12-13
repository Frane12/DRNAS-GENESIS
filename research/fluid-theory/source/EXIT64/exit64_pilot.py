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
 s0=source(0); check=diff(np.zeros_like(s0),H(0)); rel=np.linalg.norm(s0-check)/np.linalg.norm(s0); opp=np.linalg.norm(s0+check)/np.linalg.norm(s0)
 if opp<rel:raise RuntimeError(('source sign mismatch',rel,opp))
 steps=round(T/dt); dt=T/steps; times=np.linspace(0,T,steps+1)
 x=nu*r2*dt; e=np.exp(-x); w1=np.empty_like(x); w0=np.empty_like(x); small=x<1e-4; xs=x[small]; w1[small]=dt*(.5-xs/6+xs**2/24-xs**3/120); w0[small]=dt*(.5-xs/3+xs**2/8-xs**3/30); xx=x[~small]; w1[~small]=dt*(xx+np.expm1(-xx))/(xx*xx); w0[~small]=dt*(-np.expm1(-xx)/xx)-w1[~small]
 e=e[...,None]; w0=w0[...,None]; w1=w1[...,None]
 d1=np.zeros_like(s0); d2=np.zeros_like(s0); prev1=s0; prev2=np.zeros_like(s0); rows=[]
 a=nu-.385*.0015-.0001
 bins=np.linspace(0,r.max()+1e-8,161); ids=np.minimum(np.searchsorted(bins,r,side='right')-1,159); ss=(bins[:-1]+bins[1:])/2
 def gam(p):
  masses=np.bincount(ids.ravel(),weights=(np.linalg.norm(p,axis=-1)*dk**3).ravel(),minlength=len(ss)); M=masses.sum(); rr=np.linspace(0,1.09*M/(2*a),501); rho=np.minimum(rr[:,None]/ss[None,:],ss[None,:]/np.maximum(rr[:,None],1e-100)); vals=rr*(1/np.sqrt(1+rho*rho)@masses)-a*rr*rr; return float(vals.max())
 for l,t in enumerate(times):
  h=H(t)
  if l:
   s1=source(t); d1=e*d1+w0*prev1+w1*s1; s2=diff(h,d1); d2=e*d2+w0*prev2+w1*s2; prev1=s1; prev2=s2
  p1=h+d1; p2=p1+d2; F=diff(p1,d2); rows.append(dict(t=float(t),D0=norm(d1,0),D1=norm(d1,1),D2=norm(d2,0),M=norm(p2,0),Y=norm(p2,-1),F=norm(F,-1),Gamma=gam(p2)))
 g=np.array([v['Gamma'] for v in rows]); f=np.array([v['F'] for v in rows]); G=cumulative_trapezoid(g,times,initial=0); X=np.exp(G)*cumulative_trapezoid(np.exp(-G)*f,times,initial=0); out=dict(N=n,dk=dk,dt=dt,T=T,first_source_rel=float(rel),first_source_opposite=float(opp),last=rows[-1],int_Gamma=float(G[-1]),int_F=float(np.trapezoid(f,times)),int_M2=float(np.trapezoid(np.array([v['M'] for v in rows])**2,times)),X_pilot=float(X[-1]),Y_plus_X=float(rows[-1]['Y']+X[-1]),max_X=float(X.max()),rows=rows)
 print(json.dumps({k:v for k,v in out.items() if k!='rows'}),flush=True);return out
if __name__=='__main__':
 m,dk,dt=map(float,sys.argv[1:]); out=run(int(m),dk,dt);open(f'/mnt/data/exit64_{int(m)}_{dt}.json','w').write(json.dumps(out,indent=2))
