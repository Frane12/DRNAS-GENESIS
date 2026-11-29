"""NS-GRAV-08 reference; exact initial identity and reduced time evolution."""
import numpy as np
import sympy as S
from scipy.integrate import solve_ivp
import json
from pathlib import Path
def check(ok,msg):
    if not ok: raise RuntimeError(msg)
a,b,c=S.symbols('a b c',real=True)
k,p,q=map(S.Matrix,([1,0,0],[0,1,1],[1,1,1]))
u=a*S.Matrix([0,1,1]);v=b*S.Matrix([1,1,-1]);w=c*S.Matrix([1,-2,1])
T=[2*u.dot(-w.dot(p)*v+v.dot(q)*w),2*v.dot(-w.dot(k)*u+u.dot(q)*w),-2*w.dot(u.dot(p)*v+v.dot(k)*u)]
check([S.expand(t) for t in T]==[-2*a*b*c,-8*a*b*c,10*a*b*c],'exact transfer')
check(S.expand(sum(T))==0 and S.expand(T[0]+2*T[1]+3*T[2])==12*a*b*c,'energy/enstrophy')
NU=.03
KS=np.array([[1,0,0],[0,1,1],[1,1,1]])
POL=np.array([[0,1,1],[1,1,-1],[1,-2,1]],float)
POL/=np.linalg.norm(POL,axis=1)[:,None]
K2=(KS**2).sum(1)
def nonlinear(a):
    d={tuple(k):x for k,x in zip(KS,a)}
    d.update({tuple(-k):x.conj() for k,x in zip(KS,a)})
    out=[]
    for k in KS:
        b=np.zeros(3,complex)
        for p,ap in d.items():
            q=k-np.array(p);aq=d.get(tuple(q))
            if aq is not None:b+=np.dot(ap,q)*aq
        out.append(-1j*(b-k*np.dot(k,b)/np.dot(k,k)))
    return np.array(out)
def run(phi,step,tol):
    x=POL.astype(complex);x[2]*=np.exp(1j*np.deg2rad(phi))
    def rhs(t,y):
        u=y.reshape(3,3);return (nonlinear(u)-NU*K2[:,None]*u).ravel()
    ts=np.linspace(0,5,501)
    s=solve_ivp(rhs,(0,5),x.ravel(),t_eval=ts,rtol=tol,atol=tol*.01,max_step=step)
    check(s.success,'integration')
    A=s.y.T.reshape(-1,3,3)
    E=(abs(A)**2).sum(2)
    T=np.array([2*np.sum(y.conj()*nonlinear(y),axis=1).real for y in A])
    check(np.max(abs(T.sum(1)))<1e-11,'energy residual')
    check(np.max(abs(np.sum(A*KS[None,:,:],axis=2)))<1e-11,'divergence residual')
    return ts,E,T
for phi in (-90,0,90):
    t,E,T=run(phi,.02,1e-10);_,Ef,Tf=run(phi,.01,1e-12)
    err=float(np.max(abs(E-Ef)))
    check(err<1e-7,'refinement')
    z=E@K2;v=T[:,2]
    n=int(np.count_nonzero(v[:-1]*v[1:]<0))
    print(json.dumps(dict(phase=phi,initial_transfer=T[0].tolist(),peak_enstrophy=float(z.max()),reversals=n,gross_transfer=float(np.trapezoid(abs(v),t)),net_transfer=float(np.trapezoid(v,t)),max_refinement_error=err,physical_validation=False,registered_nhc_certificate=False)))
