"""R3-32: rational a posteriori absorption and initial full NS q'' for a Gaussian swirl.
Whole-space physical Lebesgue norms, unitary Fourier transform, no periodicization.
The global certificate applies only to the stated initial-data family and parameters.
"""
from fractions import Fraction as Q
from math import isqrt, factorial
from pathlib import Path
import json
S=10**22
NU=Q(2,25)
THETA=Q(99,100)
PI_LO=Q(314159,100000)
PI_HI=Q(22,7)
R0=Q(444,1000)
R1=Q(993,1000)
STRAIN=Q(3,8)
HESS=Q(4)
def atan_bounds(x):
    p=sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(12))
    return p,p+x**25/25
l5,h5=atan_bounds(Q(1,5)); l239,h239=atan_bounds(Q(1,239))
assert PI_LO<16*l5-4*h239 and 16*h5-4*l239<PI_HI
# r0(0)^4/A^8=pi^3/800, r1(0)^4/A^8=pi^3/32.
assert R0**4>PI_HI**3/800 and R1**4>PI_HI**3/32
# e>2.718 from finite Taylor series, exp(-1/2)<.607.
assert sum(Q(1,factorial(n)) for n in range(8))>Q(2718,1000)>Q(8,3)
assert Q(607,1000)**2*Q(2718,1000)>1
assert Q(1415,1000)**2>2 and Q(1733,1000)**2>3
assert (2*Q(1415,1000)+Q(1733,1000))*Q(607,1000)+3*Q(1733,1000)*Q(607,1000)**3<HESS

def root_interval(x,n):
    x=Q(x); assert x>=0 and n in (1,2,4)
    if n==1:return x,x
    z=x.numerator*S**n//x.denominator
    t=isqrt(z) if n==2 else isqrt(isqrt(z))
    lo=Q(t,S); hi=lo if lo**n==x else Q(t+1,S)
    assert lo**n<=x<=hi**n
    return lo,hi

def power_interval(x,p):
    p=Q(p); x=Q(x); assert x>0 and p.denominator in (1,2,4)
    lo,hi=root_interval(x**abs(p.numerator),p.denominator)
    if p<0:
        assert lo>0
        return 1/hi,1/lo
    return lo,hi

def up(x):
    x=Q(x)
    return Q(-(-x.numerator*S//x.denominator),S)

def expupper(x):
    assert 0<=x<256
    return up((1-x/256)**(-256))

def integral_interval(p,T,nu=NU):
    # Outward interval for integral_0^T (1+2 nu t)^(-p) dt, T=None means infinity.
    p=Q(p); assert p>1
    den=2*nu*(p-1)
    if T is None:return 1/den,1/den
    w=1+2*nu*T
    lo,hi=power_interval(w,1-p)
    return max(Q(0),(1-hi)/den),min(T,(1-lo)/den)

def integral(p,T,nu=NU):return integral_interval(p,T,nu)[1]

def certify(A,T,nu=NU):
    # s<= (3/8)A w^(-5/2); H<=4A w^(-3); exact projected residual norms bounded outward.
    S0=STRAIN*A*integral(Q(5,2),T,nu)
    IH=HESS*A*integral(3,T,nu)
    I0=R0*A*A*integral(Q(15,4),T,nu)
    I1=R1*A*A*integral(Q(17,4),T,nu)
    a=up(expupper(S0)*I0)
    b_coarse=up(expupper(2*S0)*(I1+IH*a))
    # Keep the actual growth of the L2 envelope a(t), rather than using a(T) everywhere.
    apref=expupper(S0)*R0*A*A/(2*nu*Q(11,4))
    integral_Ha=HESS*A*apref*max(Q(0),integral(3,T,nu)-integral_interval(Q(23,4),T,nu)[0])
    b= min(b_coarse,up(expupper(2*S0)*(I1+integral_Ha)))
    limit=2*PI_LO*THETA**2*nu**2
    return dict(A=A,T=T,a_upper=a,b_upper=b,b_coarse=b_coarse,product_upper=a*b,threshold_lower=limit,ratio=a*b/limit,passed=a*b<limit)

def qjets(A,L,nu=NU):
    # q=1-<u,exp(L Delta)u>/<u,u>, L>0 (squared filter length).
    # At t=0 q' agrees exactly with heat; q'' has an explicit pressure-projected nonlinear correction.
    L=Q(L); wv=1+2*L; m=Q(5,2)
    l,r=power_interval(1/(1+L),Q(3,2))
    fac=m*L*2*nu/(1+L)**2
    first=(-fac*r,-fac*l)
    lo,hi=power_interval(1/(1+L),Q(1,2))
    coef=(2*nu)**2*m*L*(2-Q(3,2)*L)/(1+L)**4
    heat=tuple(sorted((coef*lo,coef*hi)))
    lo1,hi1=power_interval(2/(3*wv+1),Q(5,2))
    lo2,hi2=power_interval(1/(2*wv),Q(5,2))
    corr=(Q(2,5)*A*A*(2/(wv+1)*lo1-hi2),Q(2,5)*A*A*(2/(wv+1)*hi1-lo2))
    full=(heat[0]+corr[0],heat[1]+corr[1])
    return dict(A=A,L=L,q1=first,q2_heat=heat,q2_nonlinear=corr,q2_full=full)

def enc(x):
    if isinstance(x,Q):return {'rational':str(x),'approx':float(x)}
    if isinstance(x,(tuple,list)):return [enc(y) for y in x]
    if isinstance(x,dict):return {k:enc(v) for k,v in x.items()}
    return x

def main():
    rows=[]
    for A in map(Q,['.01','.05','.1','.15','.2','.22','.23','.24','.25','.5','1']):
        for T in (Q(1,10),Q(1,2),Q(1),None):
            v=certify(A,T); rows.append(v)
        v=rows[-1];print('A',float(A),'global',v['passed'],'a,b',float(v['a_upper']),float(v['b_upper']),'ratio',float(v['ratio']))
    for A in map(Q,['.5','1']):
        rs=[x for x in rows if x['A']==A and x['T'] is not None];print('finite',float(A),[(float(x['T']),x['passed'],float(x['ratio'])) for x in rs])
    assert certify(Q('.23'),None)['passed'] and not certify(Q('.24'),None)['passed']
    jets=[qjets(A,L) for A in map(Q,['.22','1','2']) for L in map(Q,['.09','.25','.5','1','2'])]
    assert all(x['q1'][1]<0 for x in jets)
    assert any(x['q2_nonlinear'][0]>0 for x in jets) and any(x['q2_nonlinear'][1]<0 for x in jets)
    assert any(x['q2_heat'][0]>0 and x['q2_full'][1]<0 for x in jets)
    for x in jets:
        print('jet',float(x['A']),float(x['L']),*[float(x[k][0]) for k in ('q1','q2_heat','q2_nonlinear','q2_full')])
    out=dict(scope='whole R3 explicit Gaussian swirl; conditional bootstrap gives global smoothness for certified family members, no general regularity; q jets initial only',nu=NU,theta=THETA,r0=R0,r1=R1,rows=rows,jets=jets)
    (Path(__file__).parent/'r3_32_results.json').write_text(json.dumps(enc(out),indent=2))
if __name__=='__main__':main()
