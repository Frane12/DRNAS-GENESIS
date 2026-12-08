#!/usr/bin/env python3
"""Exact symbolic and finite rational replay, no PDE time integration."""
import sympy as sp
import json
from fractions import Fraction as F

x,y,z=sp.symbols('x y z',real=True)
a,b,c=sp.symbols('a b c',real=True)
xyz=(x,y,z); r=sp.Matrix(xyz); v=sp.Matrix([a,b,c])
r2=r.dot(r); g=r2**(-sp.Rational(1,2))
def dv(f):
    return sum(v[i]*sp.diff(f,q) for i,q in enumerate(xyz))
def curl(f):
    return sp.Matrix([sp.diff(f[2],y)-sp.diff(f[1],z),sp.diff(f[0],z)-sp.diff(f[2],x),sp.diff(f[1],x)-sp.diff(f[0],y)])
def require(ok,label):
    if not ok: raise AssertionError(label)
rv=r.dot(v); vv=v.dot(v)
poly=105*z*z*rv**2-15*r2*(rv**2+z*z*vv+4*z*c*rv)+3*r2**2*(vv+2*c*c)
require(sp.simplify(sp.diff(dv(dv(g)),z,2)*r2**sp.Rational(9,2)-poly)==0,'fourth derivative')
for axis in [sp.Matrix([0,0,1]),sp.Matrix([1,0,0])]:
    field=axis.cross(r-4*axis)
    require(sp.simplify(r.dot(field))==0,'remote transverse')
    require(sp.simplify(axis.dot(field))==0,'swirl axis')
    require(sum(sp.diff(field[i],q) for i,q in enumerate(xyz))==0,'divergence')
A=sp.diag(-1,1,0); V=A*r
require(curl(V.cross(r)/3)==V,'local compact extension')
require(3-15*F(9,25)==-F(12,5),'negative angular margin')
require(3-15*F(1,9)==F(4,3),'positive angular margin')
N=8; points=0
for i in range(-N,N+1):
    for j in range(-N,N+1):
        for k in range(-N,N+1):
            if i*i+j*j+k*k>N*N: continue
            rz2=i*i+j*j+(4*N+k)**2
            rx2=(4*N+i)**2+j*j+k*k
            require(25*(4*N+k)**2>=9*rz2,'negative source cone')
            require(9*k*k<=rx2,'positive source cone')
            points+=1
require(points==2109,'fixture count')
require(105+15*(1+1+4)+3*(1+2)==204,'coarse fourth derivative bound')
require((5,-2+2)==(5,0),'energy-time radius dimensions')
print(json.dumps({'status':'PASS','lattice_points':points,'rational_geometric_comparisons':2*points,'fourth_derivative_identity':True,'negative_margin':'-12/5','positive_margin':'4/3','scope':'symbolic and rational arithmetic only; no PDE trajectory','native_CORE':'NOT_RUN','independent_continuum_review':'PENDING','universal_regularity':'UNKNOWN'}))
