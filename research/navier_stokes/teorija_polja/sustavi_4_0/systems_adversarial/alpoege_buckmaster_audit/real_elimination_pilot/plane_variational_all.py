"""Independent variational lower certificate for actual plane patch 6.
Bernstein polynomial basis, exact rational sparse matrix assembly. Use arbitrary
numerical T only as a candidate; certify Y*T+T*Y-T*G*T with exact dyadic
products and conservative norm error. Positive difference is tested with a
high-precision factor and exact residual. This does not verify physical layer
charges or the exterior / full conforming assembly."""
from fractions import Fraction as Q
from math import comb,isqrt
import json,hashlib,time,sys
from pathlib import Path
import numpy as np, scipy.sparse as ss, scipy.sparse.linalg as sla, mpmath as mp
from collections import defaultdict
root=Path('/tmp/ab2/raw/count');p=root/'plane_credit.npz';sha=hashlib.sha256(p.read_bytes()).hexdigest();assert sha=='83f7e2cd91caf58eb2686d658aad069bdba8722b28ce7720f02873a3f7995955';z=np.load(p,allow_pickle=False);idx=int(sys.argv[1]) if len(sys.argv)>1 else 6;spec=json.loads(str(z['spec']))[idx];C=json.loads((root/'cells.json').read_text());q=C['q'];H=Q(spec['box'][2]);k=abs(spec['n'])*C['m'];seg=[tuple(Q(int(v))*Q(float.fromhex(C['H0']))/2**C['Lmax'] for v in x)for x in z[f'seg_{idx}']];ns=len(seg);assert ns==len(spec['b']) and seg[0][0]==Q(spec['box'][0]) and seg[-1][1]==Q(spec['box'][1]) and all(seg[i][1]==seg[i+1][0]for i in range(ns-1));deg=6;nr=ns*q-1;dim=deg*nr;nm=ns*(q+2)
# independently match intervals to actual plane cells and mode admissibility
cells=[(tuple(Q(float.fromhex(v))for v in c['box']),c['J'])for c in C['cells']];found=sorted([(a,b,J)for (a,b,c,d),J in cells if c==0 and a>=seg[0][0] and b<=seg[-1][1]]);assert [(a,b)for a,b,J in found]==seg and all(J>=abs(spec['n']) for a,b,J in found)
def add(a,b):
 c=[Q(0)]*max(len(a),len(b))
 for i,v in enumerate(a):c[i]+=v
 for i,v in enumerate(b):c[i]+=v
 return c
def sm(a,b):return [Q(b)*x for x in a]
def mul(a,b):
 c=[Q(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):c[i+j]+=x*y
 return c
def power(a,n):
 c=[Q(1)]
 for _ in range(n):c=mul(c,a)
 return c
def derivative(a):return [Q(i)*a[i]for i in range(1,len(a))]or[Q(0)]
def integ(a,l=Q(0),u=Q(1)):return sum((x*(u**(i+1)-l**(i+1))/Q(i+1)for i,x in enumerate(a)),Q(0))
def bern(n,i):return sm(mul(power([Q(0),Q(1)],i),power([Q(1),Q(-1)],n-i)),comb(n,i))
leg=[[Q(1)],[Q(-1),Q(2)]]
for j in range(1,q+1):leg.append(sm(add(sm(mul([Q(-1),Q(2)],leg[j]),2*j+1),sm(leg[j-1],-j)),Q(1,j+1)))
Z=[bern(deg,i)for i in range(deg)];Zd=list(map(derivative,Z));R=[bern(q,i)for i in range(q+1)];Rd=list(map(derivative,R));G=[defaultdict(Q)for _ in range(dim)];Y=[{}for _ in range(dim)];Yradmax=Q(0);t0=time.monotonic()
for s,(a,b) in enumerate(seg):
 h=b-a;r=[a,h];layers=[(Q(u),Q(v),Q(w))for u,v,w in spec['b'][s]];assert layers[0][0]==0 and layers[-1][1]==H and all(u<v and w>0 for u,v,w in layers) and all(layers[i][1]==layers[i+1][0]for i in range(len(layers)-1));mz=[[H*sum((integ(mul(Z[u],Z[v]),l/H,t/H)/w for l,t,w in layers),Q(0))for v in range(deg)]for u in range(deg)];kz=[[sum((integ(mul(Zd[u],Zd[v]),l/H,t/H)/w for l,t,w in layers),Q(0))/H for v in range(deg)]for u in range(deg)]
 loc=[(s*q+i-1,i)for i in range(q+1)if 0<s*q+i<ns*q]
 for I,i in loc:
  for j in range(q+2):
   v=h*integ(mul(mul(r,R[i]),leg[j]));Y[I*deg][s*(q+2)+j]=(v,Q(2*j+1,h));Yradmax=max(Yradmax,abs(v))
  for J,j in loc:
   rm=h*integ(mul(mul(r,R[i]),R[j]));rs=integ(mul(mul(r,Rd[i]),Rd[j]))/h+Q(k*k)*h*integ(mul(R[i],R[j]))/a
   for u in range(deg):
    row=G[deg*I+u]
    for v in range(deg):row[deg*J+v]+=rs*mz[u][v]+rm*kz[u][v]
 if s%10==0:print('assembly segments',s+1,'elapsed',round(time.monotonic()-t0,1),flush=True)
assert all(G[i][j]==G[j][i] for i,row in enumerate(G)for j in row)
print('G dimension',dim,'nnz',sum(len(r)for r in G),'Y dimension',nm,flush=True)
# Numerical solve merely proposes test coefficients T, no assumption of numerical accuracy.
rr=[];cc=[];vv=[];Yfloat=np.zeros((dim,nm))
for i,row in enumerate(G):
 for j,v in row.items():rr.append(i);cc.append(j);vv.append(float(v))
for i,row in enumerate(Y):
 for j,(r,d)in row.items():Yfloat[i,j]=float(r)*float(d)**.5
GF=ss.csc_matrix((vv,(rr,cc)),shape=(dim,dim));T=sla.splu(GF).solve(Yfloat);assert np.isfinite(T).all();print('solve max T',np.max(abs(T)),'numerical residual',np.max(abs(GF@T-Yfloat)),flush=True)
# Exact dyadic products and guaranteed norm bound on quantization.
bits=150;S=2**bits;D=2**(3*bits)
def roundQ(v):return round(v*S)
def root_mid(d):
 # floor exact sqrt at bits+20; approximation error <= 2^(-bits-20)
 s=2**(bits+20);w=d*s*s;x=isqrt(w.numerator//w.denominator);assert Q(x*x)<=w<Q((x+1)**2);return Q(x,s)
Ti=np.array([[roundQ(Q(float(t)))for t in row]for row in T],dtype=object);Tmax=max(abs(v)for v in Ti.ravel());Tbound=Q((dim+nm)*Tmax,S)
Yerr=Q(1,2*S)+Yradmax/Q(2**(bits+20));Gerr=Q(max(len(x)for x in G),2*S);Yerrnorm=Yerr*sum(len(x)for x in Y);err=2*Tbound*Yerrnorm+Tbound*Tbound*Gerr
GT=np.zeros((dim,nm),dtype=object);C1=np.zeros((nm,nm),dtype=object)
for i,row in enumerate(G):
 for j,v in row.items():GT[i,:]+=roundQ(v)*Ti[j,:]
for i,row in enumerate(Y):
 for j,(r,d)in row.items():C1[j,:]+=roundQ(r*root_mid(d))*Ti[i,:]
print('exact sparse products done',round(time.monotonic()-t0,1),flush=True)
Aint=(C1+C1.T)*S-Ti.T@GT;assert np.array_equal(Aint,Aint.T);hh=z[f'H_{idx}'];ll=z[f'L_{idx}'];K=np.empty((nm,nm),dtype=object);errround=math_ceil=(err*D).numerator//(err*D).denominator+1
for i in range(nm):
 for j in range(nm):
  v=(Q(float(hh[i,j]))+Q(float(ll[i,j])))*D;assert v.denominator==1
  K[i,j]=Aint[i,j]-int(v)-(errround if i==j else 0)
# If K>0, the arbitrary T variational bound proves stored credit <= exact G inverse credit.
Kf=np.array([[float(v)/D for v in row]for row in K]);ev=np.linalg.eigvalsh(Kf);print('variational difference approx eigen',ev[0],ev[-1],'error bound',float(err),flush=True)
if ev[0]<=0:
 out={'patch':idx,'dimension':dim,'moments':nm,'error_bound':float(err),'min_eigen_diagnostic':float(ev[0]),'max_eigen_diagnostic':float(ev[-1]),'status':'INCONCLUSIVE: selected variational candidate did not yield numerically positive margin; not failure of true credit inequality'}
else:
 # independent exact signed B40-style positive-complement proof; Cholesky proposal
 # in high precision, factor residual verified in exact dyadic integers.
 mp.mp.dps=75;pdshift=Q(2)**(int(np.floor(np.log2(ev[0]/4))));a=[[mp.mpf(int(K[i,j]))/D-(mp.mpf(pdshift.numerator)/pdshift.denominator if i==j else 0)for j in range(nm)]for i in range(nm)];F=[[mp.mpf(0) for _ in range(nm)]for _ in range(nm)];ok=True
 for k0 in range(nm):
  if a[k0][k0]<=0:ok=False;break
  d=mp.sqrt(a[k0][k0]);F[k0][k0]=d
  for i in range(k0+1,nm):F[i][k0]=a[i][k0]/d
  for i in range(k0+1,nm):
   for j in range(i,nm):a[i][j]=a[j][i]=a[i][j]-F[i][k0]*F[j][k0]
 if not ok:out={'patch':idx,'status':'INCONCLUSIVE high precision candidate pivot failed','error_bound':float(err),'min_eigen_diagnostic':float(ev[0])}
 else:
  bs=2**105;Fi=np.array([[int(mp.nint(x*bs))for x in row]for row in F],dtype=object);GG=Fi@Fi.T;gden=bs*bs;rowmax=Q(0)
  for i in range(nm):
   row=sum((abs(Q(int(K[i,j]),D)-(pdshift if i==j else 0)-Q(int(GG[i,j]),gden))for j in range(nm)),Q(0));rowmax=max(rowmax,row)
  assert rowmax<pdshift,('exact PD residual failed',float(rowmax),float(pdshift));out={'patch':idx,'dimension':dim,'moments':nm,'error_bound':float(err),'min_eigen_diagnostic':float(ev[0]),'positive_quantitative_margin':float(pdshift-rowmax),'row_residual':float(rowmax),'status':'PASS exact variational comparison of released plane credit against upper Dirichlet polynomial Gram (k^2/r bounded by k^2/a), conditional on physical layer-charge bounds'}
Path(f'/tmp/ab2/plane_variational_{idx}.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2),flush=True)
