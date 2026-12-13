"""Exact scalar and Fourier-triad checks for RAW-FIXED-LOG15 (stdlib only).
No numerical claims about general R3 trajectories.
"""
from fractions import Fraction as F
from random import Random
import json, math

def run():
    rng=Random(41615); maxima=mixtures=0; minslack=None
    # Complete polynomial certificate for t^3(1-t) <= 27/256.
    for _ in range(5000):
        a=F(rng.randint(0,200),rng.randint(1,100)); b=F(rng.randint(1,200),rng.randint(1,100))
        y=F(rng.randint(0,200),rng.randint(1,100))
        cap=F(27,256)*a**4/b**3
        assert a*y**3-b*y**4 <= cap
        if a:
            t=b*y/a
            poly=256*t**4-256*t**3+27
            assert poly==(4*t-3)**2*(16*t*t+8*t+3)>=0
            assert a*y**3-b*y**4==a**4/b**3*t**3*(1-t)
        assert a*(3*a/(4*b))**3-b*(3*a/(4*b))**4==cap
        maxima+=1
        # A weighted band envelope including the actual H_B/H fraction.
        K=F(rng.randint(8,100)); Q=K/10
        weights=[F(rng.randint(1,100),rng.randint(1,100)) for j in range(10)]
        radii=[F(rng.randint(1,100),10)**2 for j in range(10)]
        mass=[r**3/(r*r+K*K)*e for r,e in zip(radii,weights)]
        H=sum(mass); HB=sum(m for r,m in zip(radii,mass) if Q<r<=K/2)
        Bmom=sum(r**3*e for r,e in zip(radii,weights))
        assert K*K*H<=Bmom
        pos=sum(m*max(F(0),a*F(math.isqrt(r.numerator),math.isqrt(r.denominator))**3-b*r*r) for r,m in zip(radii,mass) if Q<r<=K/2)
        assert pos<=HB*cap
        assert pos/H<=HB/H*cap<=cap
        mixtures+=1
    # Exact sign example for a closed planar solenoidal triad. Complex values
    # are represented as pairs of rational real/imaginary parts. Full N on
    # every generated output (no Galerkin cutoff).
    def cadd(x,y):return (x[0]+y[0],x[1]+y[1])
    def cscale(x,a):return (x[0]*a,x[1]*a)
    def cmul(x,y):return (x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0])
    def conj(x):return (x[0],-x[1])
    def cv(a):return tuple((F(x),F(y)) for x,y in a)
    zero=cv([(0,0)]*3)
    p,q,l=(3,0,0),(0,4,0),(3,4,0)
    u={p:cv([(0,0),(1,0),(0,0)]),q:cv([(1,0),(0,0),(0,0)]),l:cv([(0,4),(0,-3),(0,0)])}
    u.update({tuple(-j for j in k):tuple(conj(z) for z in v) for k,v in list(u.items())})
    # Reverse the field to get positive cubic work.
    u={k:tuple(cscale(z,-1) for z in v) for k,v in u.items()}
    def dot(k,v):
        a=(F(0),F(0))
        for z,w in zip(k,v):a=cadd(a,cscale(w,z))
        return a
    raw={}
    for a,v in u.items():
        assert dot(a,v)==(0,0)
        for b,w in u.items():
            c=tuple(x+y for x,y in zip(a,b)); z=dot(b,v)
            z=cmul((0,-1),z)
            old=raw.get(c,zero)
            raw[c]=tuple(cadd(e,cmul(z,f)) for e,f in zip(old,w))
    N={}
    for k,v in raw.items():
        r2=sum(j*j for j in k)
        N[k]=tuple(cadd(z,cscale(dot(k,v),-F(j,r2))) for z,j in zip(v,k)) if r2 else zero
    work={k:sum(cmul(conj(a),b)[0] for a,b in zip(v,N[k])) for k,v in u.items()}
    assert [work[p],work[q],work[l]]==[9,-16,7]
    assert sum(work.values())==0
    radii={k:math.isqrt(sum(x*x for x in k)) for k in u}
    P3=sum(radii[k]**3*work[k] for k in u)
    B3=sum(F(radii[k]**5,2)*sum(a*a+b*b for a,b in v) for k,v in u.items())
    assert (P3,B3)==(188,79392)
    triad_checks=0
    for K in list(range(20,201))+[256,512,1024,10**4,10**6]:
        m={k:F(r**3,r*r+K*K) for k,r in radii.items()}
        P=sum(m[k]*work[k] for k in u)
        BH=sum(F(radii[k]**2,2)*m[k]*sum(a*a+b*b for a,b in v) for k,v in u.items())
        assert P-F(1,1000)*BH>0
        triad_checks+=1
    # Verify exponents under physical R^3 NS scaling (not normalized T3).
    # H -> H, P_B,B_H,g -> lambda^2 times old value, dt -> dt/lambda^2.
    scalechecks=0
    for L in range(1,101):
        H=F(3,10); P=F(7,11); B=F(13,17); nu=F(2,19); dt=F(5,23); g=F(9,31)
        assert (L*L*P-nu*L*L*B)*dt/(L*L)==(P-nu*B)*dt
        assert L*L*g*dt/(L*L)==g*dt
        scalechecks+=1
    kappa=10/3;c=3*kappa**4/(1024*math.pi**4)
    return dict(maximum_exact=maxima,weighted_exact=mixtures,triad_exact=triad_checks,scaling_exact=scalechecks,triad_P_r3=str(P3),triad_B_r3=str(B3),constant_c=c,reciprocal=1/c,H1_log_coefficient=8/c,smooth_log_coefficient=16/c,scope='ALGEBRA_ONLY',global_R3='OPEN')
if __name__=='__main__':print(json.dumps(run(),indent=2))
