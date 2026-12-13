"""EXIT63: signed Gaussian source bound, interval mpmath.iv (not formally verified).
Fourier transform (2pi)^-3 forward. Full R3 frequency integrals, not DNS.
"""
from pathlib import Path
import itertools, math, json, hashlib, time
from collections import defaultdict
import numpy as np
import mpmath as mp
from mpmath import iv
W=Path(__file__).parent
iv.dps=35
A=iv.mpf(1)/5; nu=iv.mpf(2)/25
sig=[iv.mpf(1),iv.mpf(1),iv.mpf(3)/2]; ctr=[(0,0,0),(1,0,0),(0,1,1)]
e=np.eye(3,dtype=int)
# polynomials q(x) = k cross pol(k) at k=-i*x. coefficients real.
# q = x cross [ (x dot (d cross ei)) * ((beta*x-d) cross ej) + v*((ei cross x) cross ej)]
# precompute terms using exact integer basis, group by monomial, factor as beta*d, d*d, v.
patterns={}
for i,j in itertools.product(range(3),repeat=2):
 p=[]
 for l,m,n in itertools.product(range(3),repeat=3):
  # n outer x, l inner dot x; m inner beta x
  for d_idx in range(3):
   fac=np.cross(e[d_idx],e[i])[l];vec=np.cross(e[n],np.cross(e[m],e[j]))*fac
   if np.any(vec):p.append((tuple(np.bincount([n,l,m],minlength=3)),tuple(map(int,vec)),('bd',d_idx)))
 for l,n,d_idx,d_j in itertools.product(range(3),repeat=4):
  fac=np.cross(e[d_idx],e[i])[l];vec=-np.cross(e[n],np.cross(e[d_j],e[j]))*fac
  if np.any(vec):p.append((tuple(np.bincount([n,l],minlength=3)),tuple(map(int,vec)),('dd',d_idx,d_j)))
 for n,m in itertools.product(range(3),repeat=2):
  vec=np.cross(e[n],np.cross(np.cross(e[i],e[m]),e[j]))
  if np.any(vec):p.append((tuple(np.bincount([n,m],minlength=3)),tuple(map(int,vec)),('v',)))
 patterns[i,j]=p

def groups(t):
 b=[s*s+2*nu*t for s in sig];out=[]
 for i in range(3):
  for j in range(i,3):
   S=b[i]+b[j];B=b[i]*b[j]/S;center=[(b[j]*ctr[i][z]+b[i]*ctr[j][z])/S for z in range(3)]
   # each unordered pair has same width and center in both orderings
   pref=A*A*sig[i]**3*sig[j]**3/S**iv.mpf('1.5')*iv.exp(-iv.mpf(sum((ctr[i][z]-ctr[j][z])**2 for z in range(3)))/(2*S))
   poly=[defaultdict(lambda:iv.mpf(0)) for _ in range(3)]
   for ii,jj in [(i,j)] if i==j else [(i,j),(j,i)]:
    beta=b[ii]/S;d=[iv.mpf(ctr[ii][z]-ctr[jj][z])/S for z in range(3)];v=1/S
    for mon,vec,kind in patterns[ii,jj]:
     val=beta*d[kind[1]] if kind[0]=='bd' else d[kind[1]]*d[kind[2]] if kind[0]=='dd' else v
     for k,c in enumerate(vec):
      if c:poly[k][mon]+=int(c)*val*pref
   poly=[{k:v for k,v in x.items() if not (v.a==0 and v.b==0)} for x in poly]
   out.append((B,center,poly))
 return out

def gram(gs,alpha):
 total=iv.mpf(0)
 for i,(B,c,p) in enumerate(gs):
  for j in range(i,len(gs)):
   D,c2,q=gs[j];D=B+D-2*alpha
   assert D.a>0
   dc=[c[z]-c2[z] for z in range(3)];mom=[]
   # self pair phase difference is exactly zero; enforce algebraic identity
   if i==j:dc=[iv.mpf(0)]*3
   for d in dc:
    mu=d/D;ms=[iv.mpf(1),mu]
    for n in range(1,6):ms.append(mu*ms[-1]-n/D*ms[-2])
    mom.append(ms)
   acc=iv.mpf(0)
   for r in range(3):
    for a,pa in p[r].items():
     for b,qb in q[r].items():
      acc+=((-1)**sum(b))*pa*qb*mom[0][a[0]+b[0]]*mom[1][a[1]+b[1]]*mom[2][a[2]+b[2]]
   # use square via **2, interval accounts for crossing zero
   total+=(1 if i==j else 2)*acc*iv.exp(-sum(x**2 for x in dc)/(2*D))/D**iv.mpf('1.5')
 return total

def upper(x):
 # round a binary64 conversion conservatively up; use for reporting and rational budgets.
 return math.nextafter(float(x.b),math.inf)
def bounds(l,h):
 t=iv.mpf([str(l),str(h)]); gs=groups(t); vals=[]
 for al in ['0.2','0.3','0.4']:
  a=iv.mpf(al);g=gram(gs,a);assert g.b>=0
  vals.append([al,upper(iv.sqrt(g.b/iv.sqrt(2*a))),upper(iv.sqrt(g.b/(2*iv.sqrt(2)*a**iv.mpf('1.5')))),upper(g)])
 return min(x[1] for x in vals),min(x[2] for x in vals),vals

def point_source(t,k):
 # direct independent real/complex Gaussian formulas from EXIT43
 t=float(t);k=np.asarray(k);Sg=np.array([1.,1.,1.5]);c=np.array(ctr);bs=Sg**2+2*.08*t;kk=np.sum(k*k,axis=-1);out=np.zeros(k.shape,complex)
 for i,j in itertools.product(range(3),repeat=2):
  S=bs[i]+bs[j];dc=c[i]-c[j];v=1/S;beta=bs[i]/S;mu=-1j*dc/S;B=bs[i]*bs[j]/S;cc=(bs[j]*c[i]+bs[i]*c[j])/S
  pref=.2**2*Sg[i]**3*Sg[j]**3*(2*np.pi)**(-1.5)*S**(-1.5)*np.exp(-np.dot(dc,dc)/(2*S));pol=np.sum(k*np.cross(mu,e[i]),axis=-1)[...,None]*np.cross(beta*k-mu,e[j])-v*np.cross(np.cross(e[i],k),e[j]);out+=pref*np.exp(-B*kk/2-1j*np.sum(k*cc,axis=-1))[...,None]*pol
 return 1j*(out-k*np.divide(np.sum(k*out,axis=-1),kk,out=np.zeros_like(kk,dtype=complex),where=kk>0)[...,None])

def check_quad(t,n):
 # product radial GL, sphere GL(mu) and uniform phi: diagnostic only
 z,w=np.polynomial.legendre.leggauss(n);r=6*(z+1);rw=6*w;mu=z;phi=np.arange(2*n)*np.pi/n
 r,mu,phi=np.meshgrid(r,mu,phi,indexing='ij');k=np.stack([r*np.sqrt(1-mu**2)*np.cos(phi),r*np.sqrt(1-mu**2)*np.sin(phi),r*mu],axis=-1)
 N=np.linalg.norm(point_source(t,k),axis=-1);ww=rw[:,None,None]*w[None,:,None]*np.pi/n*r**2
 return [float(np.sum(ww*N)),float(np.sum(ww*N*r))]

if __name__=='__main__':
 import sys
 from fractions import Fraction as F
 n=int(sys.argv[1]) if len(sys.argv)>1 else 120
 rows=[];start=time.time()
 for i in range(n):
  l=F(12*i,5*n);h=F(12*(i+1),5*n);ls=mp.nstr(mp.mpf(l.numerator)/l.denominator,17);hs=mp.nstr(mp.mpf(h.numerator)/h.denominator,17)
  # n divisible by 12 or chosen n=120: endpoints terminate in decimal; use exact decimal via Decimal.
  from decimal import Decimal,localcontext
  with localcontext() as ctx:
   ctx.prec=50;ls=str(Decimal(l.numerator)/Decimal(l.denominator));hs=str(Decimal(h.numerator)/Decimal(h.denominator))
  assert F(ls)==l and F(hs)==h
  a,b,v=bounds(ls,hs);rows.append(dict(l=str(l),h=str(h),N0=a,N1=b,alphas=v))
  if i%20==0:print(i,a,b,'sec',time.time()-start,flush=True)
 out={'n':n,'rows':rows,'diagnostics':[]}
 for t in [0,.4,1.2,2.4]:
  x=bounds(t,t);d={'t':t,'point_bounds':x[:2],'q24':check_quad(t,24),'q40':check_quad(t,40)};out['diagnostics'].append(d);print(d,flush=True)
 (W/'signed63.json').write_text(json.dumps(out,indent=2));print('seconds',time.time()-start,flush=True)
