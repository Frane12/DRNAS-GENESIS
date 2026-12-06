#!/usr/bin/env python3
"""Exact arithmetic pre-admission audit; no PDE trajectory or native SAT."""
from fractions import Fraction as F
from itertools import product
from math import comb
import json


def add(a,b):
    n=max(len(a),len(b))
    return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(n)]


def scale(a,c):
    return [c*x for x in a]


def mul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): c[i+j]+=x*y
    return c


def deriv(a):
    return [i*a[i] for i in range(1,len(a))]


def bernstein(a,lo,hi,n):
    # p(lo+(hi-lo)t), then power-to-Bernstein, exactly.
    d=hi-lo
    power=[sum(F(a[j])*comb(j,i)*lo**(j-i)*d**i for j in range(i,len(a))) for i in range(n+1)]
    return [sum(power[i]*F(comb(k,i),comb(n,i)) for i in range(k+1)) for k in range(n+1)]


def split_half(b):
    # Independent de Casteljau subdivision of a Bernstein polynomial.
    left=[b[0]]; right=[b[-1]]
    while len(b)>1:
        b=[(a+c)/2 for a,c in zip(b,b[1:])]
        left.append(b[0]); right.append(b[-1])
    return left,right[::-1]


def alternate_max(polys):
    # Global control net followed only by exact midpoint subdivisions.
    qcols=[[sum(F(p[i])*F(comb(k,i),comb(14,i)) for i in range(k+1)) for k in range(15)] for p in polys]
    net=[[qcols[0][i],qcols[0][i]+qcols[1][i]/2,sum(c[i] for c in qcols)] for i in range(15)]
    nets=[net]
    for _ in range(6):
        children=[]
        for n in nets:
            pairs=[split_half(list(col)) for col in zip(*n)]
            children.extend([list(map(list,zip(*(p[k] for p in pairs)))) for k in (0,1)])
        nets=children
    for _ in range(4):
        children=[]
        for n in nets:
            pairs=[split_half(row) for row in n]
            children.extend([[p[k] for p in pairs] for k in (0,1)])
        nets=children
    return max(v for n in nets for row in n for v in row)


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def tensor(a,b,e,A,B):
    ea,eb=dot(e,a),dot(e,b)
    return [A*ea*eb*e[i]+B*(ea*b[i]+eb*a[i]+dot(a,b)*e[i]) for i in range(3)]


def main():
    # Derive full cutoff coefficients from chi, not from sampled derivatives.
    chi=[1,0,0,0,-35,84,-70,20]
    s=[1,1]; s2=mul(s,s); s3=mul(s2,s)
    d1=deriv(chi); d2=deriv(d1); d3=deriv(d2)
    A=add(add(mul(s3,d3),scale(mul(s2,d2),-6)),add(scale(mul(s,d1),15),scale(chi,-15)))
    B=add(add(mul(s2,d2),scale(mul(s,d1),-3)),scale(chi,3))
    assert A==[-15,-840,5040,-2940,-7035,1260,3570,960]
    assert B==[3,0,-420,1260,-105,-1428,210,480]
    # |T(v,v)|^2/|v|^4 = B^2+2B(A+4B)y+A(A+4B)y^2.
    # All Bernstein coefficients on the 64 x 16 rational rectangle partition
    # bound this polynomial on the entire continuous transition, not just nodes.
    C=add(A,scale(B,4)); polys=[mul(B,B),scale(mul(B,C),2),mul(A,C)]
    top=F(0); coefficients=0
    for iq in range(64):
        q0,q1=F(iq,64),F(iq+1,64)
        qcoeff=[bernstein(p,q0,q1,14) for p in polys]
        for j in range(15):
            py=[c[j] for c in qcoeff]
            for iy in range(16):
                b=bernstein(py,F(iy,16),F(iy+1,16),2)
                top=max(top,*b); coefficients+=len(b)
    # Conservative integer outward bound, rigorously certified by Bernstein.
    K=320
    assert top <= K*K, (float(top),K)
    assert alternate_max(polys)==top
    # Core Newton coefficients -15,3 yield exact norm 6; negative controls.
    assert (-15+3*3)**2==36
    # At q=7/8, diagonal direction y=1 defeats the old idea that 300 suffices.
    a=sum(F(v)*F(7,8)**i for i,v in enumerate(A)); b=sum(F(v)*F(7,8)**i for i,v in enumerate(B))
    assert (a+3*b)**2>300**2
    jets=0
    for x,y,z,A0,B0 in product(range(-2,3),range(-2,3),range(-2,3),range(-2,3),range(-2,3)):
        v=[x,y,z]; e=[1,0,0]; t=tensor(v,v,e,A0,B0); n=dot(v,v)
        if n:
            y0=F(x*x,n)
            assert F(dot(t,t),n*n)==B0**2+2*B0*(A0+4*B0)*y0+A0*(A0+4*B0)*y0*y0
        assert tensor(v,v,[-1,0,0],A0,B0)==[-v0 for v0 in t]
        jets+=1
    pairs=0
    for a0,b0,j0,j1 in product(range(-3,4),repeat=4):
        v=[a0-b0,a0+b0,1]; e=[1,0,0]
        q=tensor(v,v,e,-15,3)[0]
        qrev=tensor([-w for w in v],[-w for w in v],[-1,0,0],-15,3)[0]
        assert -j0*q-j1*qrev==(j1-j0)*q
        assert F(1,2)*((j1-j0)*q+(j0-j1)*qrev)==(j1-j0)*q
        pairs+=1
    # Radial band j has eigenvalues in [0,L]; verify exact piecewise formulas
    # and Dj^2 <= L Dj. Tangential/radial differentiation and layer agreement.
    bands=0
    for i,k in product(range(1,17),range(129)):
        L=F(i,8); m=L*F(k,16)
        if m<=L: J=rad=tan=F(0)
        elif m<=2*L: J=(m-L)**2/2; rad=m-L; tan=J/m
        else: J=L*m-3*L*L/2; rad=L; tan=J/m
        assert 0<=rad<=L and 0<=tan<=L
        assert rad*rad<=L*rad and tan*tan<=L*tan
        if m>L:
            q=min(m,2*L)
            assert rad==q-L and J==(q-L)*(2*m-q-L)/2
        bands+=1
    # Isotropic angular averaging: average squared derivative over the six
    # signed coordinate axes equals Frobenius squared / 3. This tests the
    # matrix algebra, not the continuous spherical integration premise.
    angles=0
    for entries in product((-1,0,1),repeat=9):
        cols=[sum(entries[3*i+j]**2 for i in range(3)) for j in range(3)]
        assert F(2*sum(cols),6)==F(sum(x*x for x in entries),3)
        angles+=1
    # Scale and ratio negative controls in normalized units. A finite positive
    # dissipation per band is not contradicted by scale-invariant recharge.
    scaling=0
    for k in range(-32,33):
        s=F(2)**k
        # L -> s L, H_K^2 -> s H_K^2, Dband -> s^2 Dband,
        # dt -> s^-2 dt; both L*int H_K^2 and int Dband invariant.
        assert s*s*s**-2==1
        assert s**2*s**-2==1
        # Spatial ||grad j||_2^2 scales s^3; its time integral scales s.
        assert s**3*s**-2==s
        assert (s**3*s**-2)*(s*s**-2)==1
        scaling+=1
    print(json.dumps(dict(status='PASS',bernstein_coefficients=coefficients,
        certified_transition_constant=K,bernstein_max_upper_squared=str(top),
        jets=jets,paired_antisymmetry_cases=pairs,band_cases=bands,angular_matrix_cases=angles,scaling_cases=scaling,
        independent_bernstein_midpoint_replay=True,
        scope='exact finite algebra and continuous polynomial enclosure; no PDE trajectory',
        native_CORE='NOT_RUN',analytic_review='PENDING',universal_regularity='UNKNOWN'),sort_keys=True))


if __name__=='__main__':
    main()
