"""Symbolic certificate for a rapidly decaying axisymmetric field with swirl on R^3."""
import sympy as sp
import json
from pathlib import Path
import numpy as np
from numpy.polynomial.hermite import hermgauss
R=sp.Rational
x,y,z=sp.symbols('x y z',real=True)
s=x**2+y**2;q=s+z**2;g=sp.exp(-q)
u=sp.Matrix([-y-x*(1-2*z**2)/4,x-y*(1-2*z**2)/4,z*(1-s)/2])*g
a=u.jacobian([x,y,z])
assert sp.simplify(sp.trace(a))==0
o=sp.Matrix([a[2,1]-a[1,2],a[0,2]-a[2,0],a[1,0]-a[0,1]])
assert sp.simplify(o.dot(o)/g**2-4*((1-s)**2+s*z**2*(1+(7-2*q)**2/16)))==0
origin={x:0,y:0,z:0}
lap=sum((o.diff(t,2) for t in (x,y,z)),sp.zeros(3,1))
assert o.subs(origin)==sp.Matrix([0,0,2])
assert lap.subs(origin)==sp.Matrix([0,0,-20])
assert a[2,2].subs(origin)==R(1,2)
assert 1+R(49,64)<2 and R(1,16)<R(2,3)
def moment(t,d):
    poly=sp.Poly(sp.expand(t/g**d),x,y,z)
    answer=sp.factor(sum(coeff*sp.prod(sp.factorial2(k-1)/(2*sp.Integer(d))**(k//2) if k%2==0 else 0 for k in exp) for exp,coeff in poly.terms()))
    nodes,weights=hermgauss(14)
    v=nodes/np.sqrt(d)
    f=sp.lambdify((x,y,z),poly.as_expr(),'numpy')
    quick=np.einsum('i,j,k,ijk->',weights,weights,weights,f(v[:,None,None],v[None,:,None],v[None,None,:]))/np.pi**1.5
    assert abs(float(answer)-quick)<2.e-11
    return answer,dict(coefficient=str(answer),gaussian_denominator=d,quadrature=float(quick))
out={}
for key,f,d,c in [('E',u.dot(u)/2,2,R(71,256)),('Y',o.dot(o),2,R(383,128)),('X',sum(w*w for w in o.jacobian([x,y,z])),2,R(2933,128)),('P',o.dot(a*o),3,-R(1,54))]:
    value,info=moment(f,d);assert value==c
    out[key]=info
out['nu']=.01
out['lambda_global_flip_minus']=float((out['nu']*(2933/128)*54*(3/2)**1.5)**2)
out['examples']=[]
for L in [1,1024,4096]:
    for sign in [1,-1]:
        growth=sign*L**2.5/2-10*.01*L**2
        half_y= -sign*L**4.5*(np.pi/3)**1.5/54-.01*L**4*(2933/128)*(np.pi/2)**1.5
        out['examples'].append(dict(scale=L,sign=sign,peak_log_slope=growth,half_enstrophy_derivative=half_y))
Path('gauss06.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
print(json.dumps(out))
