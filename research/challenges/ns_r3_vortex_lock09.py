"""LOCK09: exact parameter threshold and dynamic flux algebra, not a PDE solver."""
from fractions import Fraction as F
from math import comb
from functools import lru_cache
import sympy as s
import json
r,c,k=s.symbols('r c k',real=True)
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
        for (m,n),w in b.items():out[i+m,j+n]=out.get((i+m,j+n),0)+v*w
    return out
def add(a,b):
    out=a.copy()
    for ij,v in b.items():out[ij]=out.get(ij,0)+v
    return out

def moments(k):
    g={(2*j,0):F((-1)**j*comb(8,j)) for j in range(9)}
    h={(1,1):F(1),(5,5):F(k)}
    h2=mul(h,h)
    q=mul(add({ij:2*v for ij,v in g.items()},mul({(i,j):i*v for (i,j),v in g.items()},{(0,0):1,(0,2):-1})),h2)
    e=mul(mul(g,h2),{(2,0):F(1,2),(2,2):F(-1,2)})
    out={}
    for l in range(2,13,2):
        ep=coeff(e,l); qp=coeff(q,l)
        if not ep:continue
        val=F(0)
        for i,ei in ep.items():
            for m,em in ep.items():val+=2*ei*em/F(i+m)
            for j,qj in qp.items():
                n=j+2
                if n==l:
                    val+=ei*qj*(F(2-l,2*l+1)*(-F(1,(i+l)**2))-F(1,2*l+1)/F(i+l)-F(2-l,(2*l+1)**2)/F(i+l))
                else:
                    val+=ei*qj*(F(2-n,(n-l)*(j+l+3))/F(i+n)-F(2-l,(2*l+1)*(n-l))/F(i+l))
        out[l]=-F(4,2*l+1)*val
    return sum(out.values(),F(0))

# Pressure and energy coefficients quadratic in k, hence F'/pi quartic.
pts=[(i,moments(i)) for i in [0,1,2,3,4]]
poly=s.Poly(s.interpolate([(i,s.Rational(v.numerator,v.denominator)) for i,v in pts],k),k)
assert poly.degree()==4
assert all(poly.eval(i)==s.Rational(v.numerator,v.denominator) for i in [5,10,20,40] for v in [moments(i)])
assert poly.eval(0)==-s.Rational(57552811307,288286950817490625)
assert poly.eval(20)==s.Rational(44711157214062813073352741609,214480639366748426392410502190503125)
roots=poly.intervals(eps=s.Rational(1,10**9))
positive=[(a,b,m) for (a,b),m in roots if a>0]
assert len(positive)==2 and all(m==1 for a,b,m in positive)
lo,hi,_=positive[0]; lo2,hi2,_=positive[1]
assert poly.eval(lo)<0<poly.eval(hi)
assert poly.eval(lo2)>0>poly.eval(hi2)
# Independent root-count bound: two sign changes (Descartes), two brackets.
coeffs=poly.all_coeffs(); signs=[s.sign(x) for x in coeffs if x]
assert sum(a!=b for a,b in zip(signs,signs[1:]))==2
# Direct pressure coefficient reconstruction, including exterior harmonic energy.
def direct(k):
    g={(2*j,0):F((-1)**j*comb(8,j)) for j in range(9)}
    h={(1,1):F(1),(5,5):F(k)}
    e=mul(mul(g,mul(h,h)),{(2,0):F(1,2),(2,2):F(-1,2)})
    q=mul(add({ij:2*v for ij,v in g.items()},mul({(i,j):i*v for (i,j),v in g.items()},{(0,0):1,(0,2):-1})),mul(h,h))
    total=F(0)
    for l in range(2,13,2):
        E=coeff(e,l); Q=coeff(q,l); P={}
        if not E and not Q:continue
        for j,v in Q.items():
            n=j+2; assert n>l
            P[n]=P.get(n,F(0))+v/F((n-l)*(n+l+1))
            P[l]=P.get(l,F(0))-v/F((2*l+1)*(n-l))
        # independently check boundary matching of the decaying exterior pressure
        p1=sum(P.values(),F(0)); dp1=sum(i*v for i,v in P.items())
        assert dp1==-(l+1)*p1
        head=add(P,E); acc=add({i-1:2*v for i,v in E.items()},{i-1:-i*v for i,v in P.items()})
        val=sum((v*w/F(i+j+1) for i,v in head.items() for j,w in acc.items()),F(0))+p1*p1/2
        total-=F(4,2*l+1)*val
    return total
for i in [0,20,100,220]:
    assert poly.eval(i)==s.Rational(direct(i))
# Weighted spherical radial operator adjoint and boundary correction.
r=s.symbols('r',positive=True)
b=s.Function('b')(r); v=s.Function('v')(r); ell=s.symbols('ell',integer=True,nonnegative=True); lam=ell*(ell+1)
Lb=s.diff(b,r,2)+2*s.diff(b,r)/r-lam*b/r**2
Lv=s.diff(v,r,2)+4*s.diff(v,r)/r+(2-lam)*v/r**2
adj=2*(s.diff(b,r,2)-s.diff(b,r)/r+(3-lam)*b/r**2)
bound=b*s.diff(v,r)-s.diff(b,r)*v+4*b*v/r
assert s.simplify(v*Lb+b*Lv-v*adj-s.diff(bound,r))==0
# Exact integrated check on harmonic profiles b=r^l exp(-r^2), q=r^(l-1)exp(-r^2).
# These are algebra fixtures, not independently prescribed fluid fields.
for l in range(1,7):
    bb=r**l*s.exp(-r*r); vv=r**(l-1)*s.exp(-r*r)
    ll=l*(l+1)
    direct=s.expand(vv*(s.diff(bb,r,2)+2*s.diff(bb,r)/r-ll*bb/r**2)+bb*(s.diff(vv,r,2)+4*s.diff(vv,r)/r+(2-ll)*vv/r**2))
    rearr=s.expand(2*vv*(s.diff(bb,r,2)-s.diff(bb,r)/r+(3-ll)*bb/r**2))
    # boundary at infinity zero; at origin equals 3 for l=1 and 0 otherwise.
    assert s.simplify(s.integrate(direct-rearr,(r,0,s.oo))+(3 if l==1 else 0))==0
# Symbolic general radial momentum/head derivation in abstract scalar variables.
q,b,bar,er,ev,br,advq,advb,pt,om,lapB,lapU,nu,rb,bt=s.symbols('q b bar er ev br advq advb pt om lapB lapU nu rb bt')
# r*q_t = -r advq +2e-q^2 + r*e_r-r*b_r-r*barB_r+nu*r*n.Delta u.
# q*b_t uses head equation; mean terms pair to zero in angular integral.
qt=-advq+(2*ev-q*q)/r+er-br-rb+nu*lapU
btime=-advb-q*rb+nu*lapB+pt-nu*om
raw=-btime*q-b*qt
# Weighted transport integration by parts: b advq -> -q advb+2bq^2/r.
# Terms b*b_r and b*barB_r integrate to zero by spherical mean and endpoints.
rearr=-q*(pt-nu*om)-nu*(q*lapB+b*lapU)-b*(er+2*ev/r)+(3*b/r+rb)*q*q
assert s.simplify(raw-(b*advq+q*advb-2*b*q*q/r)-b*br-b*rb-rearr)==0
print(json.dumps({'Fprime_over_pi_coeff_descending':[str(x) for x in coeffs], 'positive_root_brackets':[[str(a),str(b)] for a,b,m in positive], 'positive_root_approximations':[float((a+b)/2) for a,b,m in positive], 'values':{str(i):float(poly.eval(i)) for i in [0,5,10,15,20,40,100,220,300]}, 'rational_replay_points':9,'direct_pressure_replay_points':4,'adjoint_fixture_count':6,'scope':'initial-state rational polynomial and general flux algebra; no PDE trajectory','universal_regularity':'UNKNOWN'},indent=2))
