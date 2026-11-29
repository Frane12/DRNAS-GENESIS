#!/usr/bin/env python3
"""Independent regression for NS-GRAV-02. No NHC certification or memory writes."""
import itertools
import json
import random
from fractions import Fraction as Q
from pathlib import Path
import sympy as S

def require(ok, message):
    if not ok:
        raise RuntimeError(message)

here = Path(__file__).resolve().parent
task = json.loads((here / "joint_portfolio.json").read_text())["task"]["tasks"][0]["task"]
x = S.symbols("a H R", real=True)
a,h,r = x
require(task["n"] == 3 and task["degree"] == 4, "unexpected domain")
f = [sum(S.Rational(c)*S.prod(v**e for v,e in zip(x,p)) for c,p in terms)
     for terms in task["field"]]
require(f == [a*h,-h*h-r,-3*h*r], "unexpected reduced dynamics")
mons = [S.prod(v**e for v,e in zip(x,p)) for d in range(1,5)
        for p in itertools.product(range(d+1),repeat=3) if sum(p)==d]
lie = lambda expr: S.expand(sum(S.diff(expr,v)*g for v,g in zip(x,f)))
L = [S.Poly(lie(m),*x) for m in mons]
rows = sorted(set().union(*(set(p.monoms()) for p in L)))
A = S.Matrix([[p.coeff_monomial(e) for p in L] for e in rows])
basis = [S.factor(sum(c*m for c,m in zip(b,mons))) for b in A.nullspace()]
require(A.shape==(42,34) and len(basis)==2 and A.rank()==32, "kernel mismatch")
require(lie(a**3*r)==0 and lie(a*a*(h*h-2*r))==0, "invariant mismatch")

t=S.symbols("t",real=True)
q=1-t
ex=[q**S.Rational(2,3),-S.Rational(2,3)/q,S.Rational(2,9)/q**2]
res=[S.simplify(S.diff(e,t)-g.subs(dict(zip(x,ex)),simultaneous=True)) for e,g in zip(ex,f)]
require(res==[0,0,0], "collapse residual mismatch")
k=S.Matrix(S.symbols("kx ky kz",real=True))
K=k.dot(k)
M=k*k.T
D=3*M-K*S.eye(3)
identities=[S.expand(S.trace(M)-K),S.expand(S.trace(M.T*M)-K*K),S.expand(S.trace(D.T*D)-6*K*K)]
require(identities==[0,0,0], "tidal identity mismatch")
rng=random.Random(26)
n=0
while n<100:
    k=[rng.randint(-50,50) for _ in range(3)]
    K=sum(i*i for i in k)
    if not K:
        continue
    d=Q(rng.randint(-20,20),rng.randint(1,9))
    T=[[d*Q(i*j,K) for j in k] for i in k]
    require(sum(T[i][i] for i in range(3))==d,"trace mismatch")
    require(sum(v*v for row in T for v in row)==d*d,"Frobenius mismatch")
    require(sum((T[i][j]-(d/3 if i==j else 0))**2 for i in range(3) for j in range(3))==Q(2,3)*d*d,"trace-free mismatch")
    n+=1
print(json.dumps({"local_regression":"PASS","matrix_shape":list(A.shape),"rank":32,"kernel_basis":[str(v) for v in basis],"collapse_residuals":[str(v) for v in res],"fourier_modes_checked":n,"registered_nhc_certificate":False,"physical_validation":False}))
