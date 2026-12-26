#!/usr/bin/env python3
"""Exact center spectral moments for future P4/P5 carries; no FFT or new modes.
Store polynomial coefficients of ||D^j v_poly(s)||², j=0..3, including
all signed cross-time contractions before norm bounds. The true heat-tail
center differs by the already certified remainder; no reset or new debit.
"""
from original_axial_highorder_h1_exact import *
from original_axial_adaptive_h1_recenter import support

def norm_polynomials(v):
    p=len(v)-1
    out=[[Q(0) for _ in range(2*p+1)] for _ in range(4)]
    for i,(di,mi) in enumerate(v):
        for j in range(i,p+1):
            dj,mj=v[j]
            # Sparse shared supports: iterate smaller map, no temporary key set.
            a,b=(mi,mj) if len(mi)<=len(mj) else (mj,mi)
            z=[0,0,0,0]
            for k,ak in a.items():
                bk=b.get(k)
                if bk is None:continue
                q=sum(x*y for x,y in zip(ak,bk));qk=k2(k)
                for n in range(4):
                    z[n]+=q
                    q*=qk
            factor=1 if i==j else 2
            for n in range(4):out[n][i+j]+=Q(factor*z[n],di*dj)
    assert all(row[0]==l2square(v[0],j) for j,row in enumerate(out))
    return out

def moment_metadata(v,data):
    supports=[support(a) for a in v]
    coeffs=norm_polynomials(v)
    # Derivative moment of finite exact heat-tail difference; support contained
    # within all polynomial coefficient keys and original tail.
    L=2*max(supports,default=0)
    # A rare exact polynomial cancellation may remove tail keys at t0 etc:
    # full core+tail partition is disjoint and tail keys belong to v[0].
    rem=list(data['tail_remainder_coeff'])
    rem.append(L*rem[2])
    return dict(center_moment_polynomials=coeffs,center_coefficient_supports=supports,
                center_moment_tail_remainder_coeff=rem,
                center_moment_convention='raw L2^2, D^1, D^2, D^3; normalized periodic')

def verify_moment_metadata(v,data):
    d=moment_metadata(v,data)
    for t in (Q(0),Q(1,100),Q(1,10),Q(1,3)):
        u=coeffsum([(*a,t**i) for i,a in enumerate(v)])
        for j,row in enumerate(d['center_moment_polynomials']):
            assert sum(x*t**i for i,x in enumerate(row))==l2square(u,j)
    return d

def interval_poly(row,a,b):
    # Safe signed monomial enclosure. For small slabs use normalized local
    # Horner/Bernstein refinement if desired; no termwise absolute values.
    assert 0<=a<=b
    lo=hi=Q(0)
    for i,c in enumerate(row):
        A,B=c*a**i,c*b**i
        lo+=min(A,B);hi+=max(A,B)
    return max(Q(0),lo),max(Q(0),hi)
