"""EXIT71: rational error for mesh-free first Picard approximation.
Finite exact Gauss-Legendre sums, NOT numerical evaluation of all Gaussian terms.
Standard library only. No dependency on EXIT63 numeric bounds.
"""
from fractions import Fraction as F
from math import isqrt, comb, factorial
from pathlib import Path
import json
from functools import lru_cache
T=F(12,5); nu=F(2,25); A=F(1,5); piL=F(333,106); piU=F(22,7); scale=10**30

def up(x):
    x=F(x); return F(-(-x.numerator*scale//x.denominator),scale)
def sqrtup(x):
    x=F(x); return F(isqrt(x.numerator*scale*scale//x.denominator)+1,scale)
@lru_cache(None)
def mom(n):
    if n==0:return F(1)
    if n==1:return 2*sqrtup(2/piL)
    return (n+1)*mom(n-2)
@lru_cache(None)
def H(j):
    # ignore angular cancellation; Gaussian radial envelope of initial data
    return up(A*mom(j+1)*sum(s**(-j-1) for s in (F(1),F(1),F(3,2))))
@lru_cache(None)
def B(j,n=0,coef=F(1,2)):
    # j>=-1, n time derivatives of heat-weighted source
    return up(coef*(2*nu)**n*sum(comb(j+1,l)*H(n+l)*H(n+j+1-l) for l in range(j+2)))
def gl(n):return F(factorial(n)**4,(2*n+1)*factorial(2*n)**3)
def time_err(j,n,h):return up(T*gl(n)*h**(2*n)*B(j,2*n))
def tail_radial(j,S):
    # integral over R^3 r^(j+1) exp(-S*r^2) = 2*pi Gamma((j+4)/2)/S^((j+4)/2)
    if j==-1:return up(piU*sqrtup(piU)/S/sqrt_lower(S))
    if j==0:return up(2*piU/S**2)
    if j==1:return up(F(3,2)*piU*sqrtup(piU)/S**2/sqrt_lower(S))
    raise ValueError(j)
def sqrt_lower(x):
    x=F(x);return F(isqrt(x.numerator*scale*scale//x.denominator),scale)
def pressure_err(j,n,a,r,S):
    # GL on [0,a] and geometric panels [b,min(rb,S)] up to S.
    # relative defect 1-r_k^2 q <= exp(-S*r_k^2)+eta+c_n(a*r_k^2)^(2n+1).
    eta=gl(n)*factorial(2*n)*(r-1)**(2*n)*r**(2*n+1)
    # unprojected self-stress source bounded by r*(|H|*|H|), no factor 1/2.
    Hinf=F(33,1000)
    # using radial H0 bound (not angular)
    assert A*A*F(17,4)**2< Hinf**2*(2*piL)**3*F(65,24)
    near=up(H(0)*Hinf*tail_radial(j,S))
    mid=up(eta*B(j,coef=F(1)))
    first=up(gl(n)*a**(2*n+1)*B(j+4*n+2,coef=F(1)))
    return dict(near=up(T*near),mid=up(T*mid),first=up(T*first),total=up(T*(near+mid+first)))
def panels(a,r,S):
    p=1;b=a
    while b<S:b=min(b*r,S);p+=1
    return p

@lru_cache(None)
def Hder(n,j):return up(nu**n*H(j+2*n))
@lru_cache(None)
def srcder(which,n,j):
    v=Hder if which==0 else Pder
    return up(sum(F(comb(n,k)*comb(j+1,l),2)*v(k,l)*v(n-k,j+1-l) for k in range(n+1) for l in range(j+2)))
@lru_cache(None)
def Pder(n,j):
    if n==0:return up(H(j)+T*B(j))
    return up(nu*Pder(n-1,j+2)+srcder(0,n-1,j))
def outer_der(n,j):
    return up(sum(comb(n,k)*nu**k*(srcder(1,n-k,j+2*k)+srcder(0,n-k,j+2*k)) for k in range(n+1)))
def outer_err(n,h,j):return up(T*gl(n)*h**(2*n)*outer_der(2*n,j))
def main():
    rows=[]
    for n in (3,4,5):
      for h in (F(1,5),F(1,10),F(1,20)):
        rows.append(dict(n=n,h=h,panels=int(T/h),errors={str(j):time_err(j,n,h) for j in (-1,0,1)}))
    pr=[]
    for n,r,S in ((4,F(3,2),F(1024)),(4,F(5,4),F(4096)),(5,F(3,2),F(4096)),(5,F(3,2),F(16384))):
      a=F(1,256)
      pr.append(dict(n=n,a=a,r=r,S=S,factors=n*panels(a,r,S),errors={str(j):pressure_err(j,n,a,r,S) for j in (-1,0,1)}))
    # transfer from p1 approximation to exact second-source stress with full projector.
    # delta = chi^-1(N(p1)-N(p1star)) <= M*e+e^2/2.
    # M <= H(0)+T*B(0) independently (coarse), or inherited EXIT63 tighter bound.
    M=up(H(0)+T*B(0)); kernel=F(471,100)
    t=next(x for x in rows if x['n']==4 and x['h']==F(1,5)); p=pr[1]
    e=up(t['errors']['0']+p['errors']['0']['total']);delta=up(M*e+e*e/2)
    e1=up(t['errors']['1']+p['errors']['1']['total']); em=up(t['errors']['-1']+p['errors']['-1']['total'])
    delta0=up(Pder(0,1)*e+M*e1+e*e1)
    outer=[]
    for n in (3,4):
      for h in (F(1,10),F(1,20),F(1,40)):
        ee={str(j):outer_err(n,h,j) for j in (-1,0)}
        outer.append(dict(n=n,h=h,panels=int(T/h),time_errors=ee,d2_chi0_error=up(ee['0']+T*delta0),d2_chim1_error=up(ee['-1']+T*delta)))
    out=dict(outer=outer,status='analytic enclosure of approximation errors only; Gaussian sums not evaluated',time=rows,pressure=pr,selected=dict(time_n=4,time_h=F(1,5),pressure_n=p['n'],pressure_ratio=p['r'],pressure_S=p['S'],p1_chi0_error=e,p1_chim1_error=em,p1_chi1_error=e1,delta0_from_p1=delta0,M_upper=M,delta_from_p1=delta,d2_chi0_error=up(kernel*delta),d2_chim1_error=up(T*delta)))
    def enc(x):
      if isinstance(x,F):return {'rational':str(x),'decimal':float(x)}
      if isinstance(x,dict):return {k:enc(v) for k,v in x.items()}
      if isinstance(x,list):return [enc(v) for v in x]
      return x
    Path(__file__).with_name('exit71_audit.json').write_text(json.dumps(enc(out),indent=2)+'\n')
    for x in rows:print('time',x['n'],str(x['h']),{k:float(v) for k,v in x['errors'].items()})
    for x in pr:print('pressure',x['n'],str(x['r']),str(x['S']),x['factors'],{k:float(v['total']) for k,v in x['errors'].items()})
    for x in outer:print('outer',x['n'],str(x['h']),{k:float(v) for k,v in x['time_errors'].items()},'total',float(x['d2_chi0_error']),float(x['d2_chim1_error']))
    print('selected', {k:float(v) if isinstance(v,F) else v for k,v in out['selected'].items()})
if __name__=='__main__':main()
