"""Reproducible quadrature of the leading coefficients in the compact R3 construction."""
from itertools import permutations,product
import numpy as np
from scipy.special import roots_legendre
import json,sys

def rotations():
    return [A for p in permutations(range(3)) for s in product([-1,1],repeat=3)
            if np.linalg.det(A:=np.eye(3,dtype=int)[list(p)]*s)>0]

def test(n,e):
    # theta is the phase at t=0. Spatial y-derivatives include theta_y.
    y=(np.arange(n)+.5)*(2*np.pi/n)
    c=np.cos(y)[:,None]
    s=np.sin(y)[:,None]
    u=np.sin(y)[None,:]
    v=np.cos(y)[None,:]
    a=-c**3
    ay=3*c*c*s
    h=c*c+e*e*u*u*(1+a*a)
    g=-2*c*a*e*e*u*u
    j=2*c*c*e*e*u*u
    b=s*s+e*e*(v*v*(1+2*a*a)+(ay*u+a*a*v)**2)
    dx=2*e*e*u*v*(1+a*a)
    dy=-2*c*s+dx*a+2*e*e*u*u*a*ay
    m=h.mean()
    w=np.sqrt(h)
    I=(w*h).mean()
    A=(w*g).mean()/I
    B=g.mean()/m
    visc=-2*(w*b).mean()/I-((dx*dx+dy*dy)/w).mean()/(2*I)+2*b.mean()/m
    z,q=roots_legendre(n)
    r=(z+1)/2
    mask=np.exp(-r*r/(1-r*r))
    a2,a3,a4,a5=[float(np.sum(q*r*r*mask**p)) for p in range(2,6)]
    V=a4/a3*A-a3/a2*B
    U=a5/a3*((w*j+.5*g*g/w).mean()/I)-1.5*(a4/a3*A)**2-a4/a2*j.mean()/m+(a3/a2*B)**2
    eta=3*np.sqrt(3)*.5*g.mean()/I
    etadot=3*np.sqrt(3)*.5*(a4/a3)*(j.mean()/I-1.5*g.mean()/I*A)
    return dict(n=n,epsilon=e,periodic_euler=A-B,viscous_per_nu=visc,
                mask_integrals=[a2,a3,a4,a5],second_limit=a5/a3-a4/a2,
                compact_logC_per_lambda=V,compact_Cdd_over_C_lambda2=U+V*V,
                eta=eta,compact_etadot_over_lambda=etadot)

def check():
    group=rotations()
    if len(group)!=24 or len({tuple(A@np.array([3,6,9])) for A in group})!=24:
        raise ValueError('orbit')
    for i in range(3):
        for j in range(3):
            M=np.zeros((3,3),int)
            M[i,j]=1
            if not np.array_equal(sum(A@M@A.T for A in group),8*np.eye(3)*int(i==j)):
                raise ValueError('isotropy')
    rows=[test(n,e) for n in (256,512,1024) for e in (.1,.05,.01)]
    for v in rows:
        if min(v[k] for k in ['periodic_euler','compact_logC_per_lambda','second_limit',
                               'compact_Cdd_over_C_lambda2','compact_etadot_over_lambda'])<=0:
            raise ValueError('countertest signs')
    return dict(status='PASS',scope='finite quadrature of asymptotic coefficients, plus exact group identity',
                rotations=len(group),rows=rows,regularity='OPEN')

if __name__=='__main__':
    d=check()
    print(d['rows'][-1])
    if len(sys.argv)>1:
        with open(sys.argv[1],'w') as f:json.dump(d,f,indent=2)
