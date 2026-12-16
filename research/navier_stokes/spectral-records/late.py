"""Rational bounds for the limiting optimizer, plus floating-point finite examples."""
from fractions import Fraction as Q
from math import factorial
import numpy as np
from scipy.special import jv
from scipy.integrate import simpson
from shear import best,write

def sq(j,z):
    # J_j(2 sqrt(z))= z^(j/2) sum_l (-z)^l / (l! (l+j)!).
    # All omitted magnitudes decrease strictly past l=12.
    p=lambda m:sum(Q((-z)**l,factorial(l)*factorial(l+j)) for l in range(m+1))
    a,b=p(13),p(12)
    assert a<=b and a*b>0
    return (z**j*min(a*a,b*b),z**j*max(a*a,b*b))
def certificate():
    # Energy differences at j=0,1,2. A tail equals minus the preceding differences.
    lo=hi=Q(0)
    for j in range(3):
        a,b=sq(j,1);c,d=sq(j,2)
        lo-=(d-a)/(4 if not j else 2)
        hi-=(c-b)/(4 if not j else 2)
        bounds=[(2,4),(89,90),(36,37)][j]
        assert Q(bounds[0],1000)<lo<=hi<Q(bounds[1],1000)
        print('T',j+1,float(lo),float(hi))
    assert sq(2,2)[0]>Q(45,100)**2
    assert (1-2*Q(45,100)**2)/5 < Q(12,100)
    assert Q(8,5)*Q(89,1000)>Q(14,100)
    assert Q(12,5)*Q(37,1000)<Q(9,100)
    # Check constants in the enstrophy and ramp bounds.
    a4=Q(8,27)**2*Q(16,27)/64
    assert a4==Q(16,19683) and 1/(192*a4)==Q(81,32)**2
    assert Q(3)/(1+Q(5,4)+Q(5,4)**2)==Q(48,61)
    print('Exact rational checks passed')
def finite(n,N,panels):
    m=2.**n
    a,b=2*np.sqrt(np.array([1.,2.])-1/m)
    j=np.arange(N+1);k=np.sqrt(m**-2+j*j)
    d=(jv(j,b)**2-jv(j,a)**2)/2
    d[0]/=2
    K,M=best(k,d)
    assert 1.55<K<1.7 and M>.14
    s=np.linspace(a,b,panels+1)
    p=np.arange(-N,N+1)
    # The variable s is amplitude times time. The sign of the j=1 mode is negative.
    c=jv(-p[:,None],s)
    q=np.sqrt(p*p+m**-2)
    mask=np.clip(4*(q/K-1),0.,1.)
    def integ(h):
        active=((q>=K/h)&(q<=h*K))
        v=c*active[:,None]
        f=.25*((mask[:-1]-mask[1:])@(v[:-1]*v[1:]))
        return K*simpson(f,x=s) if K/h<=1<=h*K else 0.
    full,band,narrow=integ(np.inf),integ(2.),integ(1.3)
    assert abs(full-M)<1e-10 and abs(band-full)<1e-12 and narrow==0
    return dict(n=n,m=int(m),N=N,panels=panels,s0=a,s1=b,K_over_m=K,M_over_m=M,
                full_over_m=full,band_over_m=band,narrow_over_m=narrow,error=abs(full-M))
if __name__=='__main__':
    certificate()
    rows=[finite(n,N,H) for n in range(2,33) for N,H in ((18,256),(36,512))]
    write('late',rows)
    print('Largest error',max(r['error'] for r in rows))
