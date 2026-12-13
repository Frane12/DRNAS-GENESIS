import sympy as s
from math import prod
import json
from pathlib import Path
x,y,z,d=s.symbols('x y z d',real=True); X=s.Matrix([x,y,z]);
F=s.Matrix([z*(1-2*d*d+2*d*y),0,x*(1-2*d*d-2*d*y)])
# D_j norms: j=0, grad, Laplace, grad Laplace, Laplace squared.
def dx(p,v):return s.expand(s.diff(p,v)-2*v*p)
def lap(p):return s.expand(sum(dx(dx(p,v),v) for v in X))
def grad(vec):return [dx(p,v) for p in vec for v in X]
def moment(vec):
    p=s.Poly(s.expand(sum(t*t for t in vec)),x,y,z,d);out=0
    for (i,j,k,l),coef in p.terms():
        if any(n%2 for n in (i,j,k)):continue
        out+=coef*prod(s.Rational(s.factorial2(n-1),4**(n//2)) for n in (i,j,k))*d**l
    return s.Poly(s.expand(out),d)
polys=[];g=list(F)
for i in range(3):
    for fields in ([g,grad(g)] if i<2 else [g]):
        p=moment(fields); assert all(k[0]%2==0 for k,_ in p.terms())
        coeff=[str(p.nth(2*k)) for k in range(p.degree()//2+1)];polys.append(coeff);print(len(polys)-1,coeff,flush=True)
    g=[lap(v) for v in g]
Path(__file__).with_name('moments37.json').write_text(json.dumps(polys,indent=2))
