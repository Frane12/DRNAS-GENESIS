"""Exact arithmetic and initial-jet checks; no trajectory or native SAT solve."""
from fractions import Fraction as F
from itertools import product
import json
import sympy as s


def run():
    x,y,z,nu,e=s.symbols('x y z nu e', real=True)
    coords=(x,y,z)
    psi=s.exp(-(x*x+y*y+z*z))*(1+e*x*z**3)
    u=s.Matrix([s.diff(psi,y),-s.diff(psi,x),0])
    w=s.Matrix([s.diff(u[2],y)-s.diff(u[1],z),s.diff(u[0],z)-s.diff(u[2],x),s.diff(u[1],x)-s.diff(u[0],y)])
    div=s.simplify(sum(s.diff(u[i],coords[i]) for i in range(3)))
    assert div==0
    stretching=u.jacobian(coords)*w
    advection=w.jacobian(coords)*u
    lap=w.applyfunc(lambda v:sum(s.diff(v,q,2) for q in coords))
    plane={y:0,z:0}
    assert all(s.simplify(v.subs(z,0))==0 for v in stretching[:2]+advection[:2])
    assert s.simplify(w[0].subs(z,0))==s.simplify(w[1].subs(z,0))==0
    assert s.simplify(w[2].subs(plane)-4*(1-x*x)*s.exp(-x*x))==0
    assert s.simplify(lap[0].subs(plane)-6*e*(1-2*x*x)*s.exp(-x*x))==0
    assert s.simplify(lap[1].subs(plane))==0
    direction_rates=[]
    for X in (0,s.Rational(1,2)):
        sub={x:X,y:0,z:0}
        m=s.simplify(w[2].subs(sub)); assert m>0
        rate=s.simplify(((stretching-advection+nu*lap)[0]/w[2]).subs(sub))
        direction_rates.append(rate)
    assert direction_rates==[3*e*nu/2,e*nu]
    # Squared sine has leading coefficient (nu*e)^2/4, using unit-vector tangent jets.
    a,b=direction_rates
    assert s.expand((a-b)**2)==e**2*nu**2/4
    # Dyadic shell weights for reference R=1, ell=4^-k.
    # w_j=min(sqrt(r_j/ell),ell/r_j).  Normalize a_j by sqrt(r_j).
    weights=0; envelope=0; spikes=0
    for k,j in product(range(25),range(51)):
        wj=F(2)**(k-j) if j>=k else F(4)**(j-k)
        r=F(4)**(-j); ell=F(4)**(-k)
        assert wj==min(F(2)**(k-j),ell/r)
        assert wj>0 and wj<=1
        weights+=1
    for k in range(25):
        # sqrt(1+j)/sqrt(1+k) <= 1+max(j-k,0)
        total=F(0)
        for j in range(100):
            c=1+max(j-k,0)
            assert 1+j <= (1+k)*c*c
            wj=F(2)**(k-j) if j>=k else F(4)**(j-k)
            total+=c*wj
        # left geometric sum <=1/3, right sum <=4 (including j=k)
        assert total<=F(13,3)
        envelope+=1
    for k,n in product(range(8),range(1,21)):
        j=k+n
        # A completely misaligned isolated shell has alpha=1, a_j=2^j.
        # Its weighted contribution is 2^k, independent of fine shell j.
        assert F(2)**j*F(2)**(k-j)==F(2)**k
        spikes+=1
    # Between scales r_k and r_(k+1), use ell=r_k/s^2 for 1<=s<2.
    off_grid=0
    for k,j,h in product(range(10),range(25),(F(1),F(5,4),F(3,2),F(7,4))):
        ratio=F(2)**(k-j)*h  # sqrt(r_j/ell)
        wj=min(ratio,ratio**-2)
        upper=F(4)**(j-k) if j<=k else F(2)**(k+1-j)
        assert 0<wj<=upper
        off_grid+=1
    # Exact scaling identities for the two convolution bounds.
    for a,b in product(range(1,9),repeat=2):
        Y=F(a)**4; sqrtD=F(b)**2; ell=F(a,b)**2; r=F(1,4)
        assert F(a)**3*F(b)**3/2==Y*sqrtD*F(b,2*a)
        assert F(a)**6/r==Y*sqrtD*(ell/r)
    print(json.dumps(dict(arithmetic='PASS',pair_angle_derivative='abs(e*nu)/2',pair_squared_angle_leading='e^2*nu^2/4',shell_weight_fixtures=weights,off_grid_fixtures=off_grid,log_envelope_fixtures=envelope,isolated_shell_fixtures=spikes,convolution_scaling_fixtures=64,scope='CONDITIONAL_PDE_AND_EXACT_INITIAL_JET',trajectory='NOT_COMPUTED',native_new_decision='NOT_RUN',universal_regularity='UNKNOWN'),sort_keys=True))

if __name__=='__main__': run()
