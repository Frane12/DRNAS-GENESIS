"""Exact two-method initial flux derivative controls; not a PDE trajectory."""
import sympy as s
from fractions import Fraction as F
from math import comb
from functools import lru_cache
import json
r,c=s.symbols('r c',real=True,positive=True)
@lru_cache(None)
def leg(l,j):
    return F(s.Rational(2*l+1,2)*s.integrate(c**j*s.legendre(l,c),(c,-1,1)))
def coeff(pol,l):
    out={}
    for (i,j),v in pol.items():
        out[i]=out.get(i,F(0))+v*leg(l,j)
    return {i:v for i,v in out.items() if v}
def mul(a,b):
    out={}
    for (i,j),v in a.items():
        for (k,l),w in b.items():
            out[i+k,j+l]=out.get((i+k,j+l),0)+v*w
    return out
def add(a,b):
    out=a.copy()
    for ij,v in b.items():out[ij]=out.get(ij,0)+v
    return out
def moments(m,h):
    g={(2*j,0):F((-1)**j*comb(2*m,j)) for j in range(2*m+1)}
    hz={(j,j):F(v) for j,v in h.items()}
    h2=mul(hz,hz)
    q=mul(add({k:2*v for k,v in g.items()},mul({(i,j):i*v for (i,j),v in g.items()},{(0,0):1,(0,2):-1})),h2)
    e=mul(mul(g,h2),{(2,0):F(1,2),(2,2):F(-1,2)})
    vals={}
    for l in range(1,2*max(h)+3):
        ep=coeff(e,l); qp=coeff(q,l)
        if not ep:continue
        val=F(0)
        for i,ei in ep.items():
            for k,ek in ep.items():val+=2*ei*ek/F(i+k)
            for j,qj in qp.items():
                n=j+2
                if n==l:
                    val+=ei*qj*(F(2-l,2*l+1)*(-F(1,(i+l)**2))-F(1,2*l+1)/F(i+l)-F(2-l,(2*l+1)**2)/F(i+l))
                else:
                    val+=ei*qj*(F(2-n,(n-l)*(j+l+3))/F(i+n)-F(2-l,(2*l+1)*(n-l))/F(i+l))
        vals[l]=-F(4,2*l+1)*val
    return vals
def replay(h):
    g=(1-r*r)**8
    hz=sum(k*(r*c)**i for i,k in h.items())
    q=s.expand((2*g+r*(1-c*c)*s.diff(g,r))*hz**2)
    e=s.expand(r*r*(1-c*c)*g*hz**2/2)
    vals={}
    for l in range(2,2*max(h)+3,2):
        pl=s.Poly(s.expand(s.Rational(2*l+1,2)*s.integrate(q*s.legendre(l,c),(c,-1,1))),r)
        el=s.expand(s.Rational(2*l+1,2)*s.integrate(e*s.legendre(l,c),(c,-1,1)))
        aa=0;bb=0
        for (j,),v in pl.terms():
            aa+=v*r**(j+l+3)/(j+l+3)
            if j+2==l:bb-=v*s.log(r)
            else:bb+=v*(1-r**(j+2-l))/(j+2-l)
        p=s.expand(-(aa*r**(-l-1)+r**l*bb)/(2*l+1))
        pout=s.expand(-aa.subs(r,1)*r**(-l-1)/(2*l+1))
        assert s.simplify(s.diff(p,r,2)+2*s.diff(p,r)/r-l*(l+1)*p/r**2-pl.as_expr())==0
        assert s.simplify((p-pout).subs(r,1))==0
        assert s.simplify(s.diff(p-pout,r).subs(r,1))==0
        integrand=s.expand((p+el)*(2*el/r-s.diff(p,r)))
        vals[l]=s.simplify(-s.Rational(4,2*l+1)*(s.integrate(integrand,(r,0,1))+s.integrate(-pout*s.diff(pout,r),(r,1,s.oo))))
    return vals
rows=[]
for h,expected in [({1:1},F(-57552811307,288286950817490625)),({1:1,5:20},F(44711157214062813073352741609,214480639366748426392410502190503125))]:
    a=moments(4,h); b=replay(h)
    assert a.keys()==b.keys()
    assert all(s.Rational(v.numerator,v.denominator)==b[l] for l,v in a.items())
    assert sum(a.values())==expected
    rows.append({'h':h,'Fprime_over_pi_exact':str(expected),'approx':float(expected),'mode_replay':{str(l):str(v) for l,v in a.items()}})
assert F(rows[0]['Fprime_over_pi_exact'])<0<F(rows[1]['Fprime_over_pi_exact'])
print(json.dumps({'cases':rows,'methods_agree':True,'scope':'initial-state pressure/flux identity; C3 compact prototypes, smooth approximation argument separate; not NS trajectory','global_regularity':'UNKNOWN'},indent=2))
