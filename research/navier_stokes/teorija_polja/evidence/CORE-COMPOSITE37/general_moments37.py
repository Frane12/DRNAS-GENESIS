"""General rational axes and center displacement; exact pair Gaussian moments.
No parity-sector assertion or global entry for generic geometries.
"""
from pathlib import Path
from math import prod
import json
import sympy as s
x,y,z,t=s.symbols('x y z t',real=True); X=s.Matrix([x,y,z])
def moments(a1,a2,h):
    a1,a2,h=map(s.Matrix,(a1,a2,h));r1=X-t*h;r2=X+t*h
    a=a1.cross(r1);b=a2.cross(r2)
    # (a.grad)b+(b.grad)a, after factoring the product of two Gaussians.
    F=b.jacobian(X)*a+a.jacobian(X)*b-b*(r2.dot(a))-a*(r1.dot(b))
    def dx(p,v):return s.expand(s.diff(p,v)-2*v*p)
    def lap(p):return s.expand(sum(dx(dx(p,v),v) for v in X))
    def grad(vec):return [dx(p,v) for p in vec for v in X]
    def mom(vec):
        p=s.Poly(s.expand(sum(v*v for v in vec)),x,y,z,t);out=0
        for (i,j,k,l),coef in p.terms():
            if any(n%2 for n in (i,j,k)):continue
            out+=coef*prod(s.Rational(s.factorial2(n-1),4**(n//2)) for n in (i,j,k))*t**l
        p=s.Poly(s.expand(out),t);assert all(k[0]%2==0 for k,_ in p.terms());assert p.degree()<=4
        return [str(p.nth(2*i)) for i in range(3)]
    g=list(F);r=[]
    for i in range(3):
        r.append(mom(g))
        if i<2:r.append(mom(grad(g)))
        if i<2:g=[lap(v) for v in g]
    T=a*b.T+b*a.T
    return {'axes':[[str(v) for v in a1],[str(v) for v in a2]],'half_displacement':[str(v) for v in h],'moments':r,'tensor':mom(list(T))}
def main():
    cases=[([0,0,1],[1,0,0],[0,1,0]),([0,0,1],[s.Rational(3,5),0,s.Rational(4,5)],[1,1,0]),([0,0,1],[0,0,1],[1,0,0]),([1,0,0],[0,1,0],[0,0,1]),([0,0,1],[1,0,0],[1,2,3])]
    r=[]
    for a,b,h in cases:
        m=moments(a,b,h);r.append(m);print(m,flush=True)
    old=json.loads(Path(__file__).with_name('moments37.json').read_text());assert r[0]['moments']==old
    assert r[0]['moments']==r[3]['moments'] and r[0]['tensor']==r[3]['tensor']
    Path(__file__).with_name('general_moments37.json').write_text(json.dumps(r,indent=2))
if __name__=='__main__':main()
