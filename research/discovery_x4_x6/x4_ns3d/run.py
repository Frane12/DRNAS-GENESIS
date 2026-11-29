import sympy as s, itertools as it, json, random, copy
from pathlib import Path
from fractions import Fraction as Q
from audit import verify, build_field, digest, direct_stretching
K=[(1,0,0),(0,2,0),(0,0,1),(1,2,0),(1,0,1),(0,2,1),(1,2,1)]
# Orthogonal integer polarizations, chosen algorithmically.
def basis(k):
 k=s.Matrix(k); e=next(s.eye(3)[:,i] for i in range(3) if k.cross(s.eye(3)[:,i])!=s.zeros(3,1)); v=k.cross(e); w=k.cross(v);return [list(map(int,v)),list(map(int,w))]
B=[basis(k) for k in K]; n=2*len(K); x=s.symbols('x:'+str(n)); nu=s.Rational(1,100)
task={'modes':K,'basis':B,'nu':str(nu),'boundary':'periodic_3D_2pi','ansatz':'odd_sine_galerkin'}
# Separate symbolic implementation from rational auditor.
vel=[sum((x[2*i+j]*s.Matrix(v) for j,v in enumerate(b)),s.zeros(3,1)) for i,b in enumerate(B)]
lookup={k:(i,1) for i,k in enumerate(K)};lookup.update({tuple(-v for v in k):(i,-1) for i,k in enumerate(K)})
N=[s.zeros(3,1) for k in K]
for i,k in enumerate(K):
 for j,l in enumerate(K):
  term=-vel[i].dot(s.Matrix(l))*vel[j]/2
  for sign in [1,-1]:
   dest=tuple(a+sign*b for a,b in zip(k,l))
   if dest in lookup:
    idx,sg=lookup[dest];N[idx]+=sg*term
f=[]
for i,k in enumerate(K):
 for j,v in enumerate(B[i]):
  v=s.Matrix(v);f.append(s.expand(N[i].dot(v)/v.dot(v)))
visc=[-nu*sum(z*z for z in k)*x[2*i+j] for i,k in enumerate(K) for j in range(2)]
enc=lambda p:[[str(c),list(e)] for e,c in s.Poly(p,*x).terms() if c]
# Candidate basis includes all within-mode cross terms, and all cross-mode terms.
mon=[x[i]*x[j] for i in range(n) for j in range(i,n)]
L=[s.Poly(sum(s.diff(m,v)*g for v,g in zip(x,f)),*x) for m in mon]
rows=sorted(set().union(*(set(p.monoms()) for p in L))); A=s.Matrix(len(rows),len(mon),lambda i,j:L[j].coeff_monomial(rows[i]))
ker=A.nullspace(); E=sum(sum(z*z for z in v)*x[2*i+j]**2/4 for i,b in enumerate(B) for j,v in enumerate(b)); Z=sum(sum(z*z for z in k)*sum(z*z for z in v)*x[2*i+j]**2/4 for i,(k,b) in enumerate(zip(K,B)) for j,v in enumerate(b));
lie=lambda p,field:s.expand(sum(s.diff(p,v)*g for v,g in zip(x,field)))
certs=[]
for vec in ker:
 p=s.expand(sum(c*m for c,m in zip(vec,mon))); c={'task_sha256':digest(task),'kind':'inviscid_quadratic_invariant','density':enc(p),'lie':[]}; assert verify(task,c); certs.append(c)
# E normalization is spatial average 1/2 |u|^2, Z=1/2 |curl u|^2.
assert lie(E,f)==0
c={'task_sha256':digest(task),'kind':'viscous_nonincreasing','density':enc(E),'lie':enc(lie(E,[a+b for a,b in zip(f,visc)]))};assert verify(task,c);certs.append(c)
S=lie(Z,f); D=lie(Z,visc); assert S!=0
# Search sparse amplitudes and maximize stretching at fixed number of nonzero coordinates.
point=None
sf=s.lambdify(x,S,'math'); df=s.lambdify(x,D,'math')
for support in it.combinations(range(n),4):
 if s.Matrix([K[j//2] for j in support]).rank()!=3:continue
 for signs in it.product([-1,1],repeat=4):
  p=[0]*n
  for j,sg in zip(support,signs):p[j]=sg
  if sf(*p)+df(*p)>0:point=p;break
 if point is not None:break
assert point is not None
subs=dict(zip(x,point)); sp=s.expand(S).subs(subs); dp=D.subs(subs); ep=E.subs(subs);zp=Z.subs(subs)
witness={'task_sha256':digest(task),'kind':'positive_enstrophy_derivative','point':point,'density':enc(Z),'stretching':str(sp),'viscous':str(dp),'total':str(sp+dp)};assert verify(task,witness)
assert direct_stretching(task,point)==(Q(str(sp)),Q(str(dp)))
# Mutations including rehash to check math rather than merely task identity.
rejected=0
for c in certs:
 for key in ['density','lie']:
  bad=copy.deepcopy(c);bad[key].append(['1',[2]+[0]*(n-1)]);assert not verify(task,bad);rejected+=1
for key in ['stretching','viscous','total']:
 bad=copy.deepcopy(witness);bad[key]=str(Q(bad[key])+1);assert not verify(task,bad);rejected+=1
bad=copy.deepcopy(certs[-1]); t=copy.deepcopy(task);t['nu']=str(nu+s.Rational(1,10**50));bad['task_sha256']=digest(t);assert not verify(t,bad);rejected+=1
# For each candidate E+cZ, exact positive derivative can be obtained by scaling witness for c>0.
scaling=[]
for c in [s.Rational(1,100),s.Rational(1),s.Rational(100)]:
 v2=lie(E,visc).subs(subs)+c*dp; v3=c*sp; threshold=-v2/v3; lam=s.floor(threshold)+1; scaling.append({'c':str(c),'threshold':str(threshold),'lambda':str(lam),'derivative':str(lam**2*v2+lam**3*v3)})
result={'task':task,'variables':n,'quadratic_basis_size':len(mon),'cubic_constraints':len(rows),'inviscid_kernel_dimension':len(ker),'certificates':certs,'witness':witness,'witness_energy':str(ep),'witness_enstrophy':str(zp),'energy_derivative':str(lie(E,visc).subs(subs)),'witness_active_modes':[{'k':k,'amplitudes':point[2*i:2*i+2],'polarizations':B[i]} for i,k in enumerate(K) if any(point[2*i:2*i+2])],'scaling':scaling,'tampered_rejected':rejected,'scope':'Odd sine Fourier Galerkin projection in periodic 3D, quadratic candidate space only. Instantaneous energy and enstrophy derivatives also exact for the full smooth initial field. No global PDE regularity certificate.'}
Path(__file__).with_name('results.json').write_text(json.dumps(result,indent=2));print({k:v for k,v in result.items() if k not in ('task','certificates','witness')});print(witness['stretching'],witness['viscous'],witness['total'])
