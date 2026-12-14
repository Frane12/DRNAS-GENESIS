"""Scalar regression for the GAP63 Riccati memory composition, not a PDE solver."""
from fractions import Fraction as F
from random import Random
import json, math

d=F(19,8)
def flow(x,b,r):
    assert x>=0 and b>0 and 0<r<=1
    return r*x/(1+6*(1-r)*x/(d*b))

def check():
    rng=Random(641214)
    def q(): return F(rng.randrange(0,101),rng.randrange(1,21))
    def r(): return F(rng.randrange(1,101),100)
    n=0
    for _ in range(5000):
        y=q();x=y+q();b=q()+1;c=b+q();p=r();v=r()
        assert 0<=flow(x,b,p)-flow(y,b,p)<=p*(x-y);n+=1
        assert flow(x,b,p)<=flow(x,c,p);n+=1
        assert flow(flow(x,b,p),b,v)==flow(x,b,p*v);n+=1
        assert x-flow(x,b,p)>=y-flow(y,b,p);n+=1
    # Discrete signed-kick analogue: both damping rates use the same suffix family.
    # Clipping at zero is only an abstract positive-excursion control.
    for _ in range(2000):
        x=y=q();b=q()+1;p=r();p0=p+(1-p)*r();kicks=[]
        for j in range(8):
            k=q()-q();kicks.append(k)
            x=max(F(0),flow(x,b,p)+k);y=flow(y,b,p)
            cap=lambda a:max([F(0)]+[sum(a**(j-i)*kicks[i] for i in range(s,j+1)) for s in range(j+1)])
            assert x-y<=cap(p);n+=1
            assert cap(p)<=cap(p0);n+=1
    # Positive exp(d) series and a geometric upper bound on its remainder.
    term=F(1);lo=term
    for j in range(1,41):term*=d/j;lo+=term
    hi=lo+term*d/41/(1-d/42)
    rlo,rhi=1/hi,1/lo
    def mult(a): return F(3,8)*(1-a/(1+F(6,1)/d*(1-a)*F(3,16)))
    assert mult(rhi)>F(3,8)*(1-rlo);n+=1
    return dict(checks=n,failures=0,threshold_over_C2_lower=str(mult(rhi)),threshold_over_C2_upper=str(mult(rlo)),threshold_approx=float(mult((rlo+rhi)/2))*5000000*math.pi**2/412923,scope='abstract rational scalar checks; analytical comparison proof separate; no DNS or universal H bound')
if __name__=='__main__':print(json.dumps(check(),indent=2))
