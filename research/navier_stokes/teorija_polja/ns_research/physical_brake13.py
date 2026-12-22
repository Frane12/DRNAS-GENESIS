"""Finite exact checks for local gradient/strain coupling and remote pressure signs."""
import argparse,json,math
from pathlib import Path
from fractions import Fraction as F

def mul(a,b):
    v={}
    for i,x in a.items():
        for j,y in b.items():
            n=tuple(p+q for p,q in zip(i,j))
            if sum(n)<=4:v[n]=v.get(n,F(0))+x*y
    return v

def hessian_axis():
    # Taylor expansion of 1/|e_z+(x,y,z)| at the origin through degree 4.
    v={(0,0,1):F(2),(2,0,0):F(1),(0,2,0):F(1),(0,0,2):F(1)}
    term={(0,0,0):F(1)}; result=term.copy(); coef=F(1)
    for n in range(1,5):
        term=mul(term,v);coef*=(-F(1,2)-(n-1))/n
        for k,r in term.items():result[k]=result.get(k,F(0))+coef*r
    der=lambda k:result.get(k,F(0))*math.prod(math.factorial(i) for i in k)
    diagonal=[der((2,0,2)),der((0,2,2)),der((0,0,4))]
    assert diagonal==[-12,-12,24]
    assert all(der(k)==0 for k in ((1,1,2),(1,0,3),(0,1,3)))
    spectra=((1,1,0),(1,0,1))
    signs=[sum(v*s for v,s in zip(diagonal,T)) for T in spectra]
    assert signs==[-24,12]
    # Conservative tensor bound for fourth derivatives differentiated once.
    # Per component of gradient: 105*(4+9)+90*(2+7)+9*5=2220;
    # Euclidean bound <=4440. sum_ij ∫|w_i w_j| <=3 tr(T)=6 here.
    eps=F(1,100000)
    error=26640*eps/(1-eps)**6
    assert error<min(abs(x) for x in signs)
    # Characterize support of Newton-ball difference, in units of 1/(8π).
    for R in map(F,(1,2,7)):
        for t in (F(1,7),F(1,2),F(4,5),F(1)):
            r=t*R
            d=2/r-(3*R*R-r*r)/R**3
            assert d==(R-r)**2*(2*R+r)/(R**3*r) and d>=0
        assert -2/R**2+2*R/R**3==0 # inward derivative matches zero at boundary.
    return dict(kernel_tensor_diagonal=list(map(str,diagonal)),pressure_coefficients=list(map(str,signs)),
        support_to_separation=str(eps),remainder_scaled_bound=str(error))

def quotient():
    # Exact finite coefficient check for generic p,q, first spatial gradients
    # and D_t−νΔ of p,q, before substituting the material PDE.
    nu=F(3,10);q=F(7,4);p=F(9,8)
    gp=(F(3,5),F(-2,3),F(7,9));gq=(F(-1,4),F(3,7),F(2,5))
    Lp=F(11,7);Lq=-F(19,5)
    dot=lambda a,b:sum(x*y for x,y in zip(a,b))
    # Chain rule for F(p,q)=p/q.
    Lratio=Lp/q-p*Lq/q**2+2*nu*dot(gp,gq)/q**2-2*nu*p*dot(gq,gq)/q**3
    gk=tuple(x/q-p*y/q**2 for x,y in zip(gp,gq))
    assert Lratio==Lp/q-p*Lq/q**2+2*nu*dot(gq,gk)/q
    return str(Lratio)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path);a=p.parse_args()
    report=dict(scope='FINITE_EXACT_RATIONAL_CHECKS_NO_NEW_SAT_SEARCH',
      pressure=hessian_axis(),ratio_chain_rule=quotient())
    if a.out:
        a.out.mkdir(parents=True,exist_ok=False)
        (a.out/'physical-brake-exact.json').write_text(json.dumps(report,indent=2)+'\n')
    print('PHYSICAL-BRAKE13',report)
