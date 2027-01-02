"""Exact rational Stokes jet interpolation underpinning smooth R3 NS counterexample."""
import sympy as s
import json
from pathlib import Path
x,t=s.symbols('x t')
def heat(p):
 return s.expand(sum(t**j/s.factorial(j)*s.diff(p,x,2*j) for j in range(s.degree(p,x)//2+1)))
centers=[1,2,3]
times=[0,1]
c=[1,2,3]
omega_target=[s.eye(3),s.diag(*c)] # rows points, columns components F,G,H
der_target=[-s.eye(3),s.diag(*[-s.Rational(3,z) for z in c])]
der_target[1][0,1]=12
def f(p,i,n,d):return s.diff(p,t,d).subs({x:i,t:n})
func=[(i,n,d) for n in times for i in centers for d in [0,1]]
polys=[heat(x**j) for j in range(18)]
A=s.Matrix([[f(p,i,n,d) for p in polys] for i,n,d in func])
piv=A.rref()[1]
assert len(piv)==len(func)
A=A[:,list(piv)];p=[]
for k in range(3):
 rhs=s.Matrix([omega_target[n][i-1,k] if d==0 else der_target[n][i-1,k] for i,n,d in func]);co=A.inv()*rhs
 p.append(s.expand(sum(v*polys[j] for v,j in zip(co,piv))))
rows=[]
for n in times:
 w=s.Matrix([[f(q,i,n,0) for q in p] for i in centers]);a=s.Matrix([[f(q,i,n,1) for q in p] for i in centers]);G=w.T*w/6;B=(w.T*a+a.T*w)/6
 assert w==omega_target[n] and a==der_target[n]
 rows.append(dict(t=n,w=str(w),a=str(a),G=str(G),B=str(B),B_eigs=str(B.eigenvals())))
res=dict(degrees=list(piv),rank=len(piv),initial_polynomials=[str(q.subs(t,0)) for q in p],heat_residuals=[str(s.simplify(s.diff(q,t)-s.diff(q,x,2))) for q in p],results=rows)
(Path(__file__).parent/'reopening_exact.json').write_text(json.dumps(res,indent=2))
print(json.dumps(res,indent=2))
