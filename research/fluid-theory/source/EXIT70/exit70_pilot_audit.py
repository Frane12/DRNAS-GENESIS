"""Rational point-evaluation enclosure for reproduced binary64 EXIT64 initial nodes.
NumPy generates the original initial data; each resulting float is treated as an exact dyadic number.
"""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import json
import numpy as np
from exit70_initial_audit import exp_neg_bounds

def trig(x, sine, N=80):
    x=F(x)
    t=sum(((-1)**((j-int(sine))//2)*x**j/F(factorial(j)) for j in range(int(sine),N+1,2)),F(0))
    rem=abs(x)**(N+1)/factorial(N+1)
    return t,rem

def run():
    m=12;h=.5;A=.2;nu=.08;sig=np.array([1.,1.,1.5]);centers=np.array([[0,0,0],[1,0,0],[0,1,1.]])
    C=(2*np.pi)**-1.5; es=np.eye(3)
    z=np.arange(-m,m+1)*h;k=np.stack(np.meshgrid(z,z,z,indexing='ij'),axis=-1);r2=np.sum(k*k,axis=-1)
    v=np.zeros((2*m+1,)*3+(3,),complex)
    for i in range(3):v+=1j*A*C*sig[i]**3*np.cross(k,es[i])*np.exp(-(.5*sig[i]**2+nu*0)*r2-1j*np.sum(k*centers[i],axis=-1))[...,None]
    mid=rad=F(0)
    for j in range(-m,m+1):
        c=v[:,j+m,:,2].ravel();a=sum((F(float(x)) for x in c.real),F(0));b=sum((F(float(x)) for x in c.imag),F(0))
        co,ec=trig(j,False);si,ei=trig(j,True)
        mid+=a*co-b*si;rad+=abs(a)*ec+abs(b)*ei
    mid/=8;rad/=8
    sin,ds=trig(F(1,2),True)
    fac_lo=4*(sin-ds)**2;fac_hi=4*(sin+ds)**2
    assert mid-rad>0
    v_lo=(mid-rad)*fac_lo;v_hi=(mid+rad)*fac_hi
    l2,u2=exp_neg_bounds(2);l25,u25=exp_neg_bounds(F(5,2));uzlo=(2*l2+l25)/5;uzhi=(2*u2+u25)/5
    lo=uzlo-v_hi;hi=uzhi-v_lo
    assert lo>F(568,100000)
    return dict(status='exact dyadic evaluation of reproduced binary64 initial nodes; lower bound on chi0 error',N=25,point=[0,2,0],component='z',physical_exact_lower=float(uzlo),physical_exact_upper=float(uzhi),reconstruction_lower=float(v_lo),reconstruction_upper=float(v_hi),error_at_point_lower=float(lo),error_at_point_upper=float(hi),chi0_lower_certified_decimal_floor=str(lo.numerator*10**12//lo.denominator)+'/1000000000000')
if __name__=='__main__':
    out=run();Path(__file__).with_name('exit70_pilot_audit.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
