"""Exact rank of actual stored pin/forcing polynomial pairings restricted to
admissible axisymmetric, time-periodic, solenoidal swirl tests in one cell.
Finite-field specialization of the multiquadratic number field of normalized
Legendre polynomials. No claim about approximation errors or global Y_f."""
import numpy as np, sympy as sp, json, hashlib, sys
from pathlib import Path
from fractions import Fraction as Q
P=15791;roots={2:4849,3:5624,5:6054,7:3423,11:6426,13:7569,17:2191,19:3826}
assert sp.isprime(P) and all(v*v%P==k for k,v in roots.items())
M={n:h for h,n in (s.split('  ',1)for s in Path('/tmp/ab2/manifest').read_text().splitlines())};base=Path('/tmp/ab2/raw/count/holds')
def qm(x):
 x=Q(x);return x.numerator*pow(x.denominator,-1,P)%P
def sm(n):
 z=1
 for p,k in sp.factorint(n).items():z=z*pow(roots[int(p)],int(k),P)%P
 return z
def mod32(x):
 u=np.ascontiguousarray(x,dtype=np.float32).view(np.uint32);e=((u>>23)&255).astype(np.int32);assert (e!=255).all();m=(u&0x7fffff).astype(np.int64)+(e!=0)*2**23;ex=np.where(e,e-150,-149);powers=np.array([pow(2,j,P) for j in range(-149,105)],dtype=np.int64);v=m*powers[ex+149]%P;return np.where(u>>31,(-v)%P,v)
def rank(a):
 a=a.copy();n,m=a.shape;k=0;cols=[]
 for j in range(m):
  idx=np.flatnonzero(a[k:,j]);
  if not len(idx):continue
  q=k+idx[0];a[[k,q]]=a[[q,k]];a[k,j:]=a[k,j:]*pow(int(a[k,j]),-1,P)%P
  if k+1<n:a[k+1:,j:]=(a[k+1:,j:]-a[k+1:,j,None]*a[k,j:][None,:])%P
  k+=1;cols.append(j)
  if k==n:break
 return k,cols
x=sp.Symbol('x');bubble=(1-x*x)**3 # value and first 2 derivatives vanish on edges
N=11;tests=[sp.Poly(bubble*x**i,x) for i in range(N)]
leg=[sp.Poly(sp.legendre(p,x),x) for p in range(N)]
def integ(poly):
 return sum((Q(int(c.p),int(c.q))*Q(2,i[0]+1) for i,c in poly.terms() if i[0]%2==0),Q(0))
def moment(pol,weight):
 return np.array([[sm(2*p+1)*qm(integ(leg[p]*f*weight))%P for f in pol]for p in range(N)],dtype='int64')
D=[f.diff() for f in tests];one=sp.Poly(1,x);m0=moment(tests,one);m1=moment(D,one)
C={tuple(c['id']):c for c in json.load(open('/tmp/ab2/raw/count/cells.json'))['cells']}
results=[];acc=np.empty((96,0),np.int64)
for name in ['11_5_0','11_6_0','11_7_0','11_7_1','12_0_10']:
 p=base/(name+'.npz');sha=hashlib.sha256(p.read_bytes()).hexdigest();assert sha==M['count/holds/'+p.name];z=np.load(p);box=[Q(float.fromhex(v))for v in C[tuple(map(int,name.split('_')))]['box']];r0,r1,z0,z1=box;R=sp.Poly(sp.Rational((r0+r1)/2)+sp.Rational((r1-r0)/2)*x,x);mr0=moment(tests,R);mr1=moment(D,R);dr=qm(2/(r1-r0));dz=qm(2/(z1-z0));g={f:{} for f in ('Xb','Xc')}
 for n in z.files:
  f,i,j=n.rsplit('_',2)
  if f in g and int(i)==0:g[f][int(j)]=z[n]
 out=[];labels=[]
 for l in sorted(set(g['Xb'])|set(g['Xc'])):
  a,b=g['Xb'].get(l),g['Xc'].get(l);ref=a if a is not None else b
  if a is None:a=np.zeros_like(ref)
  if b is None:b=np.zeros_like(ref)
  assert a.shape==b.shape==(48,9,N,N)
  for part in ('real','imag') if l else ('real',):
   v=mod32(getattr(np.concatenate([a,b],axis=0),part));
   # r*grad(v_phi e_phi): comp phi, derivative r => r*f_r;
   # comp r, derivative phi => -f; comp phi, derivative z => r*f_z.
   def q(a,L,R):return ((L.T@a)%P@R)%P
   T=(dr*q(v[:,3],mr1,m0)-q(v[:,1],m0,m0)+dz*q(v[:,5],mr0,m1))%P
   out.append(T.reshape(96,-1));labels.extend((l,part,i,j) for i in range(N) for j in range(N))
 A=np.concatenate(out,axis=1);k,cols=rank(A);kb,_=rank(A[:48]);kc,_=rank(A[48:]);acc=np.concatenate([acc,A[:,cols]],axis=1);ka,cs=rank(acc);acc=acc[:,cs]
 rec={'cell':name,'sha256':sha,'test_columns':A.shape[1],'Xb_rank':kb,'Xc_rank':kc,'joint_rank':k,'joint_cumulative_rank':ka,'pivot_labels':[labels[i]for i in cols]};results.append(rec);print({k:v for k,v in rec.items()if k!='pivot_labels'},flush=True)
 if ka==96:break
report={'prime':P,'square_roots':roots,'results':results,'status':'exact ranks for stored polynomial pairings on local divergence-free swirl tests; no error propagation or global B.41 rank certified'};Path('/tmp/ab2/solenoidal_rank_second.json').write_text(json.dumps(report,indent=2))
