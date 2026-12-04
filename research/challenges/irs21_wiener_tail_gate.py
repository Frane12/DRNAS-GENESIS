#!/usr/bin/env python3
"""IRS-21: continuous Wiener tail gate on the unchanged periodic 3D stress datum.

Mathematical scope: mean-zero, incompressible, unforced, 2pi-periodic NS.
A=sum |u_k|/|k|, B=sum |k| |u_k|, nu=1 in this experiment.
Fourier convolution and Cauchy-Schwarz give A'+(nu-A)B<=0.
A(T)<nu ensures smooth continuation from a regular T (integrable B bounds
the velocity-gradient supremum). For enstrophy Z, split the cubic Fourier
sum by its smallest wavevector; each of the three portions is bounded by
A*||Delta u||_2^2 using |p||q||r| <= |q|^2|r|^2/|p| for the smallest p.
Consequently Z' <= -(nu-3A)||Delta u||_2^2, so A(T)<nu/3 implies decay
for every later time. Norms use normalized volume.
This is ONLY a conditional endpoint gate: no evidence that the actual
solution reaches T is supplied by the floating-point Galerkin diagnostic.
"""
from fractions import Fraction as Q
from collections import Counter
from functools import lru_cache
from itertools import product
from math import isqrt
import argparse
import json

@lru_cache(None)
def lattice_square_upper():
    K=32
    scale=10**10
    counts=Counter(i*i+j*j+k*k for i in range(-K,K+1)
                   for j in range(-K,K+1) for k in range(-K,K+1)
                   if i or j or k)
    finite=sum(Q((n*scale+s*s-1)//(s*s),scale) for s,n in counts.items())
    # Beyond cube radius K: shell m has 24m^2+2 points, each |k|>=m.
    # Integral-test upper bounds for the remaining decreasing sums.
    return finite+Q(24,K)+Q(2,3*K**3)

def sqrt_upper(q,grid=10**12):
    q=Q(q)
    if q<0: raise ValueError("negative square")
    n=(q.numerator*grid**2+q.denominator-1)//q.denominator
    s=isqrt(n)
    return Q(s+(s*s<n),grid)

def reference_A_upper(rows):
    total=Q(0)
    previous=(0,0,0)
    for row in rows:
        k=tuple(row["k"])
        if len(k)!=3 or any(type(i) is not int for i in k) or k<=previous:
            raise ValueError("invalid or unordered positive wavevector")
        previous=k
        re=list(map(Q,row["re"])); im=list(map(Q,row["im"]))
        if len(re)!=3 or len(im)!=3 or any(sum(a*b for a,b in zip(k,v)) for v in (re,im)):
            raise ValueError("non-solenoidal coefficient")
        total+=2*sqrt_upper(sum(x*x for x in re+im)/sum(i*i for i in k))
    return total

def gate(rows,error_upper,nu=1):
    """The error upper bound is a HYPOTHESIS, not an internally certified fact."""
    nu=Q(nu); err=Q(error_upper); C=Q(21,5)
    if nu<=0 or err<0: raise ValueError("invalid input")
    if lattice_square_upper()>=C*C: raise ArithmeticError("lattice bound")
    a=reference_A_upper(rows); bound=a+C*err
    return {"status":"CONDITIONAL_ONLY","A_reference_upper":str(a),
            "assumed_H1_error_upper":str(err),"A_exact_conditional_upper":str(bound),
            "regularity_tail_if_error_proved":bound<nu,
            "enstrophy_decay_tail_if_error_proved":bound<nu/3,
            "max_error_for_regularity_strict":str((nu-a)/C),
            "max_error_for_decay_strict":str((nu/3-a)/C),
            "lattice_square_upper":str(lattice_square_upper()),"C":str(C)}

def selftest():
    rows=[{"k":[1,0,0],"re":["0","0","0"],"im":["0","1/10","0"]}]
    assert reference_A_upper(rows)==Q(1,5)
    assert gate(rows,Q(1,100))["enstrophy_decay_tail_if_error_proved"]
    assert not gate(rows,Q(1,20))["enstrophy_decay_tail_if_error_proved"]
    assert not gate(rows,Q(1,2))["regularity_tail_if_error_proved"]
    try:
        reference_A_upper([{"k":[1,0,0],"re":["1","0","0"],"im":["0","0","0"]}])
    except ValueError:
        pass
    else:
        raise AssertionError("non-solenoidal input accepted")
    assert sqrt_upper(Q(2))**2>=2
    assert gate(rows,Q(1,25))["status"]=="CONDITIONAL_ONLY"

def numerical_reference(N,dt,T):
    import numpy as np
    if N not in (24,40,48) or dt<=0 or T<=0:
        raise ValueError("unsupported diagnostic parameters")
    steps=round(T/dt)
    if abs(steps*dt-T)>1e-10: raise ValueError("endpoint must be on numerical grid")
    x=np.arange(N)*2*np.pi/N
    X,Y,Z=np.meshgrid(x,x,x,indexing="ij")
    u=np.array([16*np.sin(Y)+np.sin(Z),np.zeros_like(X),
                16*(np.sin(X)-np.sin(X+Y))])
    k=np.fft.fftfreq(N,1/N); kz=np.fft.rfftfreq(N,1/N)
    K=np.array(np.meshgrid(k,k,kz,indexing="ij"))
    k2=np.sum(K*K,axis=0); safe=np.where(k2==0,1,k2)
    mask=np.max(np.abs(K),axis=0)<N/3
    def fft(v): return np.fft.rfftn(v,axes=(-3,-2,-1))
    def inv(v): return np.fft.irfftn(v,s=(N,N,N),axes=(-3,-2,-1))
    def proj(v): return (v-K*np.sum(K*v,axis=0)/safe)*mask
    def cross(a,b):
        return np.array([a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]])
    def curl(v): return 1j*cross(K,v)
    def nl(v): return proj(fft(cross(inv(v),inv(curl(v)))))
    weight=np.full(K.shape[1:],2.0)
    weight[:,:,0]=1; weight[:,:,-1]=1
    def diag(v,t):
        vn=np.sqrt(np.sum(np.abs(v)**2,axis=0))/N**3
        vn[0,0,0]=0
        w=inv(curl(v))
        return {"t":t,"A":float(np.sum(weight*vn/np.sqrt(safe))),
                "Z":float(.5*np.mean(np.sum(w*w,axis=0))),
                "omega_max_sampled":float(np.sqrt(np.max(np.sum(w*w,axis=0))))}
    v=proj(fft(u))
    E=np.exp(-k2*dt); Eh=np.exp(-k2*dt/2)
    samples=[]; stride=max(1,round(.1/dt))
    for i in range(steps+1):
        if i%stride==0 or i==steps: samples.append(diag(v,i*dt))
        if i==steps: break
        a=nl(v); b=nl(Eh*(v+dt*a/2)); c=nl(Eh*v+dt*b/2); d=nl(E*v+dt*Eh*c)
        v=proj(E*v+dt*(E*a+2*Eh*b+2*Eh*c+d)/6)
    V=np.fft.fftn(inv(v),axes=(-3,-2,-1))/N**3
    coeff=[]; scale=10**10
    for k in product(range(-6,7),repeat=3):
        if k<=(0,0,0): continue
        pivot=max(range(3),key=lambda j:abs(k[j]))
        a=V[:,k[0]%N,k[1]%N,k[2]%N]
        vs=[]
        for vec in (a.real,a.imag):
            b=[Q(round(float(x)*scale),scale) for x in vec]
            b[pivot]=-sum(k[j]*b[j] for j in range(3) if j!=pivot)/k[pivot]
            vs.append(b)
        if any(v for b in vs for v in b):
            coeff.append({"k":list(k),"re":list(map(str,vs[0])),"im":list(map(str,vs[1]))})
    return {"N":N,"dt":dt,"T":T,"samples":samples,"coefficients":coeff,
            "endpoint_gate":gate(coeff,Q(1,25)),
            "full_PDE_verdict":"UNKNOWN",
            "scope":"Numerical reference; no validated bridge from initial state to T."}

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--N",type=int,default=24)
    p.add_argument("--dt",type=float,default=.005)
    p.add_argument("--T",type=float,default=5)
    args=p.parse_args()
    selftest()
    print(json.dumps(numerical_reference(args.N,args.dt,args.T)))
