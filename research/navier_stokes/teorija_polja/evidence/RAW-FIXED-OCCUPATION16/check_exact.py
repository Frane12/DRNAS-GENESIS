"""Exact scalar and discrete-shell checks, not a Navier--Stokes certificate."""
from fractions import Fraction as F
from random import Random
import json, math


def run():
    rng=Random(41616)
    cap_checks=layer_checks=shell_checks=composition_checks=0
    for _ in range(5000):
        K=F(rng.randint(1,100),rng.randint(1,30)); r=K*F(rng.randint(0,100),200)
        A=F(rng.randint(0,200),rng.randint(1,100)); b=F(rng.randint(1,200),rng.randint(1,100))
        assert r*r+2*K*K<=F(9,4)*K*K
        a=F(3,2)*A*K; cap=a*a/(4*b)
        assert cap-(a*r-b*r*r)==(a-2*b*r)**2/(4*b)>=0
        cap_checks+=1
        # Exact layer cake, on piecewise constant nonnegative functions.
        values=[F(rng.randint(0,50),rng.randint(1,10)) for j in range(12)]
        dt=[F(rng.randint(1,30),rng.randint(1,50)) for j in values]
        M=F(rng.randint(0,70),rng.randint(1,10))
        def layer(v,w,cap):
            nodes=sorted(set([F(0),cap]+[x for x in v if 0<x<cap]))
            return sum((q-p)*sum(d for x,d in zip(v,w) if x>p) for p,q in zip(nodes,nodes[1:]))
        direct=sum(d*min(x,M) for x,d in zip(values,dt))
        assert direct==layer(values,dt,M)
        layer_checks+=1
        # F <= C X^2 implies the truncated comparison without time regularity.
        C=F(rng.randint(1,20),rng.randint(1,20)); L=F(rng.randint(0,40),rng.randint(1,20))
        pos=[C*x*x*F(rng.randint(0,100),100) for x in values]
        left=layer(pos,dt,C*L*L)
        right=C*sum(d*min(x,L)**2 for x,d in zip(values,dt))
        assert left<=right==C*layer([x*x for x in values],dt,L*L)
        composition_checks+=1
        # Discrete Fourier shell Cauchy: A^2/N <= local enstrophy.
        amps=[F(rng.randint(0,100),rng.randint(1,30)) for j in range(12)]
        xs=[]; ds=[]
        for j in range(1,len(amps)+1):
            X=sum(amps[:j])**2/j; D=sum(v*v for v in amps[:j]); assert X<=D
            xs.append(X); ds.append(D)
        assert max(xs)<=ds[-1]
        shell_checks+=1
    # An energy-budget-only scalar model with infinitely many concentrated intervals.
    # D_j=2^j, length_j=4^-j: integral D finite, integral D^2 infinite.
    for n in range(1,101):
        assert sum(F(2**j,4**j) for j in range(1,n+1))==1-F(1,2**n)
        assert sum(F(4**j,4**j) for j in range(1,n+1))==n
        # exact infinite tail after clipping D^2 at 4^n
        m=n+17
        clipped=sum(F(min(4**j,4**n),4**j) for j in range(1,m+1))
        assert clipped==n+(1-F(1,4**(m-n)))/3
        assert n<clipped<n+F(1,3)
    kappa=10/3;c=3*kappa**4/(1024*math.pi**4)
    return dict(cap_exact=cap_checks,layer_cake_exact=layer_checks,composition_exact=composition_checks,shell_exact=shell_checks,scalar_negative_controls=100,constant_c=c,necessary_weak_L2_tail_eta1=1/c,necessary_weak_L2_tail_eta_limit2=8/c,necessary_log_average_F=1,scope='ALGEBRA_ONLY',global_R3='OPEN')
if __name__=='__main__':print(json.dumps(run(),indent=2))
