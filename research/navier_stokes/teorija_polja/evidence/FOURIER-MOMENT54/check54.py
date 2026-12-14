"""Rational continuum Fourier moment cap; no DNS. Python standard library."""
from fractions import Fraction as F
from math import isqrt
import json
from pathlib import Path
D=10**12
p,ph=F(333,106),F(355,113)
nu,A=F(2,25),F(1,5)
U0,G0=F(823,1000),F(1566,1000)
B,c=F(732,1000),F(3175,100000)
assert F(822877022875173007,10**18)<U0
assert F(1565871544135550137,10**18)<G0
assert B*B>A*A*(2+F(27,8)**2)
assert 4*c*c*(2*p)**3>1
assert U0*G0<691200*p*p*nu**4
w=F(999,1000)*(2*nu)**4*(2*p)**2
r=F(9,8)**8
assert w*r/(72900*p*p*nu**4)<F(2,9)**4
assert w/(2*p)**2<(2*nu)**4

def floorroot5(x):
    """floor(D*x**(1/5))/D for x>=0, integer comparisons only."""
    N=x.numerator*D**5//x.denominator
    hi=1 << ((N.bit_length()+4)//5)
    lo=0
    while hi-lo>1:
        m=(hi+lo)//2
        if m**5<=N:lo=m
        else:hi=m
    y=F(lo,D)
    assert y**5<=x<(y+F(1,D))**5
    return y

def rootsup(x):
    y=F(isqrt(x.numerator*D*D//x.denominator)+1,D)
    assert (y-F(1,D))**2<=x<y*y
    return y

def run(h,steps):
    u,I=U0,F(0); rows=[]
    for n in range(1,steps+1):
        I+=h*u
        H=4*ph*(B+c*I)**2/5
        R2=floorroot5((u/H)**2)
        z=1+4*nu*h*R2/7
        u1=min(u,rootsup(u*u/z**5))
        assert 0<u1<=u
        u=u1
        T=n*h+u*u/(4*nu*w*r)
        rows.append(dict(t=str(n*h),U_upper=str(u),I_upper=str(I),R2_lower=str(R2),T_upper=str(T),T_decimal=float(T)))
    best=min(rows,key=lambda a:F(a['T_upper']))
    return dict(h=str(h),steps=steps,best=best,rows=rows)

# Three rational grids of the comparison envelope, NOT time convergence of NS.
res=[run(F(1,4),80),run(F(1,16),320),run(F(1,64),1280)]
# Sharpness of the static moment inequality is by analytic ball saturation,
# not by this rational sweep. Each step certifies both root directions.
assert all(F(x['best']['T_upper'])<F(37511425781507076307827721,1655775846223621875000000) for x in res)
out=dict(scope='R3 analytic majorant; not DNS or arbitrary-data regularity',source='SYNTHESIS48/49 and FOURIER-CLOCK53',rounding_denominator=D,root_checks=2*sum(x['steps'] for x in res),runs=res)
Path(__file__).with_name('results54.json').write_text(json.dumps(out,indent=2)+'\n')
for x in res:print(x['h'],x['best'])
print('root checks',out['root_checks'])
