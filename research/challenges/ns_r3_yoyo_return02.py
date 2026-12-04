"""Exact polynomial/rational checks for directional enstrophy and cutoff.
Not a PDE trajectory, native SAT certificate, or independent analytic proof.
"""
import hashlib
import json
from itertools import product
from pathlib import Path
import sympy as s

x, y, z = s.symbols('x y z', real=True)
X = s.Matrix([x, y, z])
vs = (x, y, z)
P = -s.Matrix([x*(1-z*z)-2*y, y*(1-z*z)+2*x, z*(x*x+y*y-2)])
J = P.jacobian(X)-P*X.T
S = (J+J.T)/2
W = s.Matrix([J[2,1]-J[1,2], J[0,2]-J[2,0], J[1,0]-J[0,1]])
Q = s.expand(W.dot(W))
N = s.expand(W.dot(S*W))
H = s.expand(sum(Q*W.diff(t).dot(W.diff(t))-W.dot(W.diff(t))**2 for t in vs))

def bounds(p, r):
    p = s.Poly(p, *vs)
    a = p.coeff_monomial(1)
    err = sum(abs(c)*r**sum(k) for k,c in p.terms() if any(k))
    return a-err, a+err

def main():
    assert s.expand(s.trace(J)) == 0
    origin = dict.fromkeys(vs, 0)
    assert W.subs(origin) == s.Matrix([0,0,-4])
    assert (Q.subs(origin), N.subs(origin), H.subs(origin)) == (16,32,0)
    r = s.Rational(1,8)
    ql,qu = bounds(Q,r); nl,nu = bounds(N,r); hl,hu = bounds(H,r)
    assert ql > 0 and nl > 0 and hu >= 0
    stretch_lower = (1-3*r*r/2)*nl/qu
    direction_upper = hu/ql**2
    assert stretch_lower >= s.Rational(7,4)
    assert direction_upper <= s.Rational(1,4)
    assert stretch_lower-direction_upper >= s.Rational(3,2)
    # The pointwise critical tail inequality, squared to remove radicals.
    t=s.symbols('t', real=True)
    assert s.expand(27*t**4-256*(t-1)**3-(t-4)**2*(27*t*t-40*t+16)) == 0
    assert s.expand(27*t*t-40*t+16-27*(t-s.Rational(20,27))**2) == s.Rational(32,27)
    # Trace-free matrix identity in an orthonormal frame aligned with xi.
    a,b,c,d,e=s.symbols('a b c d e', real=True)
    A=s.Matrix([[a,c,d],[c,b,e],[d,e,-a-b]])
    assert s.expand(s.trace(A*A)-s.Rational(3,2)*(a+b)**2-(a-b)**2/2-2*(c*c+d*d+e*e)) == 0
    # Sharp squared Sobolev constant C_S^3=16/(27*pi^4).
    Cs3=16/(27*s.pi**4)
    coeff=s.simplify(2*s.Rational(27,256)*Cs3/9)
    assert coeff == 1/(72*s.pi**4)
    assert s.simplify(2/coeff) == 144*s.pi**4
    # Rational outward constant C_S <= 1/5 follows already from pi>3.
    assert s.Rational(16,27*3**4) < s.Rational(1,125)
    assert 2*s.Rational(27,256)*s.Rational(1,125)/9 == s.Rational(3,16000)
    tail_cases=0
    for h,k in product(map(s.Rational,(1,2,4,8)),(s.Rational(1,2),1,s.Rational(3,2),2,3,4,5,8,16)):
        v=k*h
        assert 256*h*max(v-h,0)**3 <= 27*v**4
        tail_cases+=1
    # Fixed-energy concentration b=l^2; amplitude l^3, rate l^5.
    scaling_cases=0
    for l in map(s.Rational,(1,2,4,8,16,32,64,128)):
        b=l*l; amp=l**3; rate=l**5; volume=s.Rational(1,64)/b**3
        assert amp**2/b**3 == 1
        assert amp*b == rate
        assert rate*volume**s.Rational(2,3) == l/16
        assert rate**2*volume == b*b/64
        assert b*b/rate == 1/l
        scaling_cases+=1
    print(json.dumps(dict(arithmetic='PASS',scope='R3_CONDITIONAL_AND_INITIAL_FIELD',tail_fixtures=tail_cases,scaling_fixtures=scaling_cases,stretch_lower=str(stretch_lower),direction_upper=str(direction_upper),cube_net_lower='3/2 for reference viscosity <=1',coefficient=str(coeff),energy_product_threshold=str(2/coeff),trajectory='NOT_COMPUTED',native_new_decision='NOT_RUN',universal_regularity='UNKNOWN',source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()),sort_keys=True))

if __name__ == '__main__': main()
