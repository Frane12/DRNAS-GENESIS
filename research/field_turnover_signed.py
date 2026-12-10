"""Piecewise signed q''' enclosure for finite Galerkin turnover.
Exact-arithmetic theorem conditional on independent derivative bounds.
Floating root evaluation is not a directed-rounding certificate.
"""
import math
from scipy.optimize import brentq

def signed_bracket(qp,qpp,ranges,h):
    if not (qp>0 and qpp<0 and h>0 and ranges):return None
    if not all(math.isfinite(x) and math.isfinite(y) and x<=y for x,y in ranges):return None
    H=len(ranges)*h
    if qpp+h*sum(max(0,hi) for _,hi in ranges)>=0:return None
    def curve(s,col):
        val=qp+qpp*s
        for i,k in enumerate(ranges):
            left=i*h
            if s<=left:break
            dt=min(h,s-left)
            val+=k[col]*dt*(s-left-dt/2)
        return val
    if curve(H,1)>0:return None
    return (brentq(lambda x:curve(x,0),0,H,xtol=1e-13),
            brentq(lambda x:curve(x,1),0,H,xtol=1e-13))

def signed_q3(nlo,nhi,emin,emax,error):
    if not (emin>0 and emax>=emin and nlo<=nhi and error>=0):raise ValueError('invalid enclosure')
    return (nlo/(emax if nlo>=0 else emin)**4-error,
            nhi/(emin if nhi>=0 else emax)**4+error)
