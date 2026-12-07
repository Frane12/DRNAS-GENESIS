#!/usr/bin/env python3
"""Exact scalar identities and scale controls, not a PDE solver or CORE gate."""
import json
from fractions import Fraction as Q
from itertools import product
import sympy as sp

x,y,z,tau,nu=sp.symbols('x y z tau nu', positive=True)
r2=x*x+y*y+z*z
W=tau**-2*sp.exp(-r2/(2*nu*tau))
q=sp.factor((-sp.diff(W,tau)-nu*sum(sp.diff(W,xj,2) for xj in (x,y,z)))/(2*W))
assert sp.simplify(q-(5/(2*tau)-3*r2/(4*nu*tau**2)))==0
assert sp.simplify(q.subs(z*z,sp.Rational(10,3)*nu*tau-x*x-y*y))==0
# Exact C_N from Fourier split, L1->L2 and L2->Linf composition.
C_N=sp.simplify((sp.Rational(3,2))**sp.Rational(3,2)*2**sp.Rational(3,2)/(3*sp.pi**2))
assert C_N==sp.sqrt(3)/sp.pi**2
r=sp.symbols('r', positive=True)
assert sp.integrate(1,(r,0,1))+sp.integrate(r**(-sp.Rational(3,2)),(r,1,sp.oo))==3
assert (Q(4)-1)/8-Q(3,16)==Q(3,16)
assert Q(3,16)/3==Q(1,16)
# Unit dimensions: L,T. q=(0,-1), volume=(3,0), nu=(2,-1).
assert (0+Q(2,3)*3-2,-1+Q(2,3)*0+1)==(0,0)
# Critical Gaussian source: test exact sign on rational radius^2, time and viscosity.
signs=0
for T,N,j in product(range(1,9),range(1,9),range(0,41)):
    time=Q(T,7); visc=Q(N,5); rr=Q(j,12)*visc*time
    val=Q(5,2)/time-Q(3,4)*rr/(visc*time*time)
    assert (val>0)==(j<40) and (val==0)==(j==40)
    signs+=1
# NS rescaling of the signed pressure impulse, vorticity and critical volume.
scales=0
for n,d,a,v,energy,h in product(range(1,5),range(1,5),range(1,5),range(1,5),range(1,3),range(1,3)):
    l=Q(n,d); A=Q(a); V23=Q(v); E=Q(energy); H=Q(h)
    assert (A/l**2)*(V23*l**2)==A*V23
    assert (H/l**4)*(V23*l**2)/(A/l**2)==H*V23/A
    assert (H/l**4)*(l**2)==H/l**2
    assert E*l/E==l
    scales+=1
# Angular sign of the compact remote swirl used in the actual initial field.
# q=(e_z dot n)^2 >= 9/25 and v transverse to n and e_z.
assert 3-15*Q(9,25)==-Q(12,5)
print(json.dumps({'status':'PASS','gaussian_sign_fixtures':signs,'scaling_fixtures':scales,'nash_constant':'sqrt(3)/pi^2','critical_volume_constant':'1/(16*C_N^(2/3))','scalar_q':'5/(2*tau)-3*r^2/(4*nu*tau^2)','scope':'exact algebra, scalar negative control; no NS time integration','native_CORE':'NOT_RUN','independent_continuum_review':'PENDING','universal_regularity':'UNKNOWN'}))
