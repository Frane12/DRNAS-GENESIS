"""Exact finite Galerkin quartic and sextic Lyapunov synthesis. Not a PDE proof."""
import json, random, copy, math
from fractions import Fraction as Q
from pathlib import Path
import sympy as s
from fourier_audit import build_field, lie, add, scale, dot, digest
from verify_x5 import verify

root=Path(__file__).parent
T=json.loads((root/'task.json').read_text()); n=2*len(T['modes']); x=s.symbols('x:'+str(n)); nu=s.Rational(T['nu'])
F,D=build_field(T)
expr=lambda p:sum(s.Rational(str(c))*math.prod(a**k for a,k in zip(x,e)) for e,c in p.items())
# Independent symbolic convective construction (rather than auditor's output loop).
K=list(map(tuple,T['modes'])); bases=T['basis']; vel=[sum((x[2*i+j]*s.Matrix(v) for j,v in enumerate(b)),s.zeros(3,1)) for i,b in enumerate(bases)]
lookup={k:(i,1) for i,k in enumerate(K)}; lookup.update({tuple(-v for v in k):(i,-1) for i,k in enumerate(K)})
N=[s.zeros(3,1) for k in K]
for i,k in enumerate(K):
 for j,l in enumerate(K):
  term=-vel[i].dot(s.Matrix(l))*vel[j]/2
  for sign in (1,-1):
   dest=tuple(a+sign*b for a,b in zip(k,l))
   if dest in lookup:
    idx,sg=lookup[dest];N[idx]+=sg*term
f=[s.expand(N[i].dot(s.Matrix(v))/dot(v,v)) for i,b in enumerate(bases) for v in b]
d=[-nu*dot(k,k)*x[2*i+j] for i,k in enumerate(K) for j in range(2)]
assert f==list(map(expr,F)) and d==list(map(expr,D))
der=lambda p,g:s.expand(sum(s.diff(p,v)*h for v,h in zip(x,g)))
e=[s.Rational(dot(v,v),4) for b in T['basis'] for v in b]; z=[e[2*i+j]*dot(k,k) for i,k in enumerate(T['modes']) for j in range(2)]
E=sum(c*v*v for c,v in zip(e,x)); Z=sum(c*v*v for c,v in zip(z,x)); S=der(Z,f); dissip=[2*nu*z[i]*dot(T['modes'][i//2],T['modes'][i//2]) for i in range(n)]
assert der(E,f)==0 and der(E,d)==-2*nu*Z
mons=[x[i]*x[j] for i in range(n) for j in range(i,n)]; es=[s.Poly(m,*x).monoms()[0] for m in mons]
G=s.Poly(4*nu*E*Z,*x); diag=[G.coeff_monomial(m*m) for m in mons]; assert all(g>0 for g in diag)
L=[s.Poly(s.diff(S,v)/3,*x) for v in x]; B=s.Matrix([[p.coeff_monomial(m) for m in mons] for p in L]); C=B*s.diag(*[1/g for g in diag])*B.T
# exact rational Schur complement; strict Sylvester test, no numeric acceptance.
A=s.diag(*[4*v for v in dissip]);
def pd(m):
 m=[list(row) for row in m.tolist()]; n=len(m)
 for i in range(n):
  a=m[i][i]
  if a<=0:return False
  for j in range(i+1,n):
   for k in range(j,n):
    m[j][k]-=m[j][i]*m[i][k]/a; m[k][j]=m[j][k]
 return True
hi=1
while not pd(hi*A-C):hi*=2
lo=s.Rational(0); hi=s.Rational(hi)
for _ in range(24):
 mid=(lo+hi)/2
 if pd(mid*A-C):hi=mid
 else:lo=mid
b=hi
cert={'task_sha256':digest(T),'kind':'quartic_sextic_monotonicity','b':str(b),'scope':'finite_odd_sine_galerkin','sixth_crossover':'1'}
assert verify(T,cert)
# Find an exact lower bound on b from amplitude rescalings of random shapes.
rng=random.Random(20261129); best=(Q(0),None)
from fourier_audit import parse
pe=s.Poly(E,*x); pz=s.Poly(Z,*x); ps=s.Poly(S,*x); pp=s.Poly(-der(Z,d),*x)
# exact integer/rational evaluation of sparse polynomials
terms=lambda p:[(a,Q(str(c))) for a,c in p.terms() if c]
def ev(p,v):return sum(c*math.prod(a**k for a,k in zip(v,e)) for e,c in p)
ET,ZT,ST,DT=map(terms,(pe,pz,ps,pp)); NQ=Q(str(nu))
points=[[-1,0,-1,0,-1,0,0,-1,0,0,0,0,0,0]]
for _ in range(500):points.append([rng.choice([-2,-1,0,0,0,1,2]) for i in range(n)])
for v in points:
 if not any(v):continue
 ee,zz,ss,dd=[ev(p,v) for p in (ET,ZT,ST,DT)]
 if ss<0:v=[-a for a in v];ss=-ss
 if ss==0:continue
 bound=ss*ss/(16*NQ*ee*zz*dd)
 if bound>best[0]:best=(bound,{'shape':v,'scale':str(2*dd/ss),'E':str(ee),'Z':str(zz),'S':str(ss),'D':str(dd)})
# Note optimal amplitude for lower bound is 2D/S.
assert best[0]>0
witness={'task_sha256':digest(T),'kind':'lower_bound_witness','point':best[1]['shape'],'scale':best[1]['scale'],'bound':str(best[0])}
assert verify(T,witness)
rejected=0
for key,value in [('b','0'),('b',str(best[0]/2)),('sixth_crossover','0'),('task_sha256','bad'),('scope','full_PDE')]:
 c=dict(cert);c[key]=value;assert not verify(T,c);rejected+=1
for key,value in [('bound',str(best[0]+1)),('scale','0')]:
 c=dict(witness);c[key]=value;assert not verify(T,c);rejected+=1
# Check the exact viscosity scaling of the certificate on new tasks.
viscosity_tests=[]
for viscosity in ['1/10','1/1000','1/'+str(10**50)]:
 task=dict(T,nu=viscosity); cc=dict(cert,task_sha256=digest(task),b=str(Q(cert['b'])*(NQ/Q(viscosity))**2))
 assert verify(task,cc)
 viscosity_tests.append({'nu':viscosity,'b':cc['b'],'verified':True})
out={'viscosity_tests':viscosity_tests,'independent_field_match':True,'task':T,'quartic_certificate':cert,'lower_bound_certificate':witness,'synthesis_interval':[str(lo),str(hi)],'b_certified':float(b),'b_lower_bound':float(best[0]),'witness':best[1],'shape_tests':len(points),'monomials':len(mons),'schur_dimension':n,'stretching_terms':len(ps.terms()),'tampered_rejected':rejected,'physical_validation':False,'nhc_status':'UNKNOWN','scope':'Finite Fourier Galerkin model only, quartic and sextic monotonicity; not resolution-uniform nor global PDE proof.'}
(root/'results.json').write_text(json.dumps(out,indent=2));print(json.dumps({k:v for k,v in out.items() if k!='task'},indent=2))
