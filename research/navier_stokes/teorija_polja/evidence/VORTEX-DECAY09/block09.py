"""VORTEX-DECAY09. Check exponents, a non-NS balance curve, and the last-crossing ledger."""
from pathlib import Path
import math,json,random
from fractions import Fraction as R
import sympy as sp
from scipy.integrate import quad
# Monomials in M, initial energy, level, exp[-4(1+J*)]
A=(-R(5,4),-R(3,4),R(5,4),0)
V=(-R(5,2),R(3,2),-R(3,2),0)
b=(*A[:3],1)
assert tuple(2*u+v for u,v in zip(b,V))==(-5,0,1,2)
assert tuple(R(6,5)*u+v for u,v in zip(b,V))==(-4,R(3,5),0,R(6,5))
assert R(5,3)+5==R(20,3)
# Analytical rescaling for two disjoint copies plus a fixed background.
e,y,x,p,z,h,nu,rate,Xb,Pb=sp.symbols('e y x p z h nu rate Xb Pb', positive=True)
B=sp.sqrt(h/e);L=sp.sqrt(e*z/(y*h))
assert sp.simplify(e*B**2-h)==0
assert sp.simplify(y*B**2*L**2-z)==0
assert sp.simplify(x*B**2*L**4-e*x*z**2/(y**2*h))==0
P0=p*B**3*L**sp.Rational(9,2)
assert sp.simplify(P0-p*e**sp.Rational(3,4)*z**sp.Rational(9,4)/(y**sp.Rational(9,4)*h**sp.Rational(3,4)))==0
D=x*B**2*L**4+Xb
g=(rate/2+nu*D+Pb)/P0
assert sp.simplify(rate-2*(P0*g-Pb-nu*D))==0
assert sp.simplify((B*L**sp.Rational(5,2))**sp.Rational(6,5)/L**3-B**sp.Rational(6,5))==0
# Discrete dyadic paths with repeated returns. Positive per-step dissipation weights.
rng=random.Random(14905);steps=0;worst=0.
for case in range(500):
    m=rng.randint(2,30)
    path=[0]
    for j in range(1,m+1):
        for _ in range(rng.randrange(16)):
            dest=rng.randint(-6,j-1)
            while path[-1]!=dest:path.append(path[-1]+(1 if path[-1]<dest else -1))
        while path[-1]<j:path.append(path[-1]+1)
    last=[len(path)-1-path[::-1].index(i) for i in range(m+1)]
    first=[path.index(i) for i in range(m+1)]
    assert first[0]==0 and last[-1]==first[-1] and last==sorted(last)
    loss=[rng.uniform(.01,2.)for _ in path[:-1]]
    weighted=lambda bounds:sum(2**(i/4)*sum(loss[bounds[i]:bounds[i+1]]) for i in range(m))
    assert weighted(last)<=weighted(first)*(1+1e-12)
    total=0.
    for i in range(m):
        assert min(path[last[i]:])>=i
        total+=2**(.75*i)*sum(l*2**(-.5*q) for l,q in zip(loss[last[i]:],path[last[i]:]))
    ratio=total/weighted(first)
    assert ratio<=1/(1-2**(-.75))+1e-12
    worst=max(ratio,worst);steps+=len(loss)
# Normalized example, z=2**s. These are integrals of scalar timing factors only.
def clock(s):return math.log(2+s)*2**(-1.25*s)
def cost(s):return math.log(2+s)*2**(-.25*s)
def integral(f,j):
    return quad(f,j,j+1,epsabs=1e-110,epsrel=1e-11)[0]
rows=[]
for j in [1,4,8,16,32,64,128,256]:
    rows.append(dict(j=j,duration=integral(clock,j),core_energy_loss_per_nu=integral(cost,j),
        weighted_loss_per_nu=2**(.25*j)*integral(cost,j),
        normalized_duration=2**(1.25*j)*integral(clock,j),
        log=math.log(2+j)))
out=dict(NS_solution=False,identities='disjoint profile scaling, enstrophy balance, layer and viscosity exponents',
    paths=500,path_steps=steps,worst_convolution_ratio=worst,geometric_constant=1/(1-2**(-.75)),
    normalized_clock_rows=rows)
Path('block09.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
print(out)
