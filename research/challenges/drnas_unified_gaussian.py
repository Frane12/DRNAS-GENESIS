#!/usr/bin/env python3
"""Initial-field diagnostic for the #215/#216 reversed c=2 Gaussian field on R3.
Symbolic norm/production integrals; non-certified quadrature for V layer distribution.
Not a PDE trajectory or native CORE decision.
"""
import sympy as s
import numpy as np
import math,json
from numpy.polynomial.legendre import leggauss
from drnas_unified_gate import QC
x,y,z=s.symbols('x y z',real=True); coords=(x,y,z); v=s.Matrix(coords)
P=-s.Matrix([x*(1-z*z)-2*y,y*(1-z*z)+2*x,z*(x*x+y*y-2)])
J=P.jacobian(coords)-P*v.T
assert s.expand(s.trace(J))==0
S=(J+J.T)/2
W=s.Matrix([J[2,1]-J[1,2],J[0,2]-J[2,0],J[1,0]-J[0,1]])
Q=s.expand(W.dot(W)); N=s.expand((W.T*S*W)[0]); H=s.expand(sum(Q*W.diff(c).dot(W.diff(c))-(W.dot(W.diff(c)))**2 for c in coords))
G=W.jacobian(coords)-W*v.T

def integ(poly,p):
    out=0
    for powers,c in s.Poly(s.expand(poly),*coords).terms():
        if any(k%2 for k in powers): continue
        out+=c*s.prod(s.factorial2(k-1)/s.Integer(p)**(k//2) for k in powers)
    return s.simplify(out*(2*s.pi/s.Integer(p))**s.Rational(3,2))
U=integ(P.dot(P),2); Y=integ(Q,2); X=integ(sum(g*g for g in G),2); prod=integ(N,3)
assert s.simplify(U-23*s.pi**s.Rational(3,2)/4)==0
assert s.simplify(Y-143*s.pi**s.Rational(3,2)/8)==0
calc=s.lambdify((x,z),[q.subs(y,0) for q in (Q,N,H)],'numpy')

def diagnose(n,L):
    nodes,weights=leggauss(n); r=(nodes+1)*L/2; dr=weights*L/2
    rr,zz=np.meshgrid(r,r,indexing='ij'); vol=(4*math.pi*rr*dr[:,None]*dr[None,:]).ravel()
    q,nn,h=calc(rr,zz); e=np.exp(-(rr**2+zz**2)/2); m=(e*np.sqrt(q)).ravel()
    sig=(e*nn/q).ravel(); direction=np.maximum(0,(h/q**2).ravel())
    results=[]
    for orientation,b in [(o,b) for o in (1,-1) for b in (1,16,256,4096,65536)]:
        mu=1/math.sqrt(b); V=np.maximum(0,orientation*sig-mu*direction)
        R2=np.dot(vol,V**2); P1=np.dot(vol,V*m); yy=float(Y)
        overlap2=9*R2*P1**2/yy**3
        # Piecewise-constant histogram with sample weights. Not an enclosure.
        idx=np.argsort(V)[::-1]; val=V[idx]; w=vol[idx]; mask=val>0; val=val[mask]; w=w[mask]
        if len(val)==0:
            M=layer=0.
        else:
            rad2=(3*np.cumsum(w)/(4*math.pi))**(2/3)
            increments=val-np.r_[val[1:],0.]
            csum=np.cumsum(rad2*increments)
            M=csum[-1]; hvals=np.r_[val,0.]; mtail=np.r_[0.,csum]
            # For cutoff h, integrate distribution above h and rescale to physical field.
            Qtail=mtail*math.sqrt(b); delta=np.maximum(0,Qtail-QC); phi=np.minimum(delta,delta**2/4)
            frac=np.divide(phi,Qtail,out=np.zeros_like(phi),where=Qtail>0)
            layer=np.min((hvals+(val[0]-hvals)*frac)*b**2.5)
        g_overlap=overlap2*(b*b*yy)**2/(144*math.pi**4)
        g_signed=(orientation*b**4.5*float(prod)-b**4*float(X))/(b*b*yy)
        results.append(dict(orientation=orientation,b=b,mu=mu,q_overlap=math.sqrt(overlap2),M_over_nu=math.sqrt(b)*M,layer_bound_diagnostic=layer,overlap_bound_diagnostic=g_overlap,signed_initial_rate_exact_formula=g_signed))
    return results
out={'scope':'INITIAL_FIELD_DIAGNOSTICS_ONLY','norms_exact':{k:str(v) for k,v in [('U',U),('Z',Y),('X',X),('P',prod)]},'resolutions':{f'{n}x{n}, L={L}':diagnose(n,L) for n,L in [(96,7),(192,8),(384,10)]},'native_CORE':'NOT_RUN','R3_trajectory':'NOT_COMPUTED','universal_regularity':'UNKNOWN'}
print(json.dumps(out,indent=2))
