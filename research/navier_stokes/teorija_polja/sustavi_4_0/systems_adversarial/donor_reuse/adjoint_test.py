"""Independent forward and backward Fourier-Galerkin sign audit for eqs. (2)-(5).
No continuum error or long-time regularity claim. Fourier axis convention xyz.
"""
import json
import sys
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.fft import fftn, ifftn

def run(n,shift,tol,nu=.015):
    # K=2, all Galerkin modes. n>3K suffices for quadratic projected RHS.
    k = np.indices((5,5,5)).reshape(3,-1)-2
    ix = (slice(None),*(k%n))
    L = np.sum(k*k,axis=0)
    ph = np.exp(1j*shift*np.sum(k,axis=0))
    tf = .45
    def grid(x):
        a = np.zeros((3,n,n,n),complex)
        a[ix] = ph*x
        return ifftn(a,axes=(1,2,3),norm='forward').real
    def hat(a):
        return fftn(a,axes=(1,2,3),norm='forward')[ix]*np.conj(ph)
    def proj(x):
        return (x-k*np.sum(x*k,axis=0)/np.maximum(L,1))
    def curl(x):
        return 1j*np.cross(k.T,x.T).T
    def ip(x,y):
        return np.vdot(x,y).real
    def adv(v,h):
        return hat(sum(a*grid(1j*b*h) for a,b in zip(grid(v),k)))
    def rhs(t,u):
        u=u.reshape(3,-1)
        return (-proj(adv(u,u))-nu*L*u).ravel()
    rng = np.random.default_rng(8149)
    r = rng.normal(size=(3,125))+1j*rng.normal(size=(3,125))
    start = proj((r+r[:,::-1].conj())*.035/(1+.3*L))
    start[:,L==0]=0
    kw = dict(method='DOP853',rtol=tol,atol=tol/100)
    sol = solve_ivp(rhs,[0,tf],start.ravel(),dense_output=True,**kw)
    assert sol.success
    v=sol.y[:,-1].reshape(3,-1)
    om=curl(v)
    Z,A=.5*ip(om,om),ip(L*v,L*v)
    B=-adv(om,om)
    b=proj(B)/np.sqrt(2*Z*A)
    Y=ip(L*v,rhs(tf,v).reshape(3,-1))
    P=ip(v,B)
    h=ip(v,b)
    x=nu*np.sqrt(A/(2*Z))
    def adjoint(s,z):
        test=z[:-3].reshape(3,-1)
        u=sol.sol(s).reshape(3,-1)
        conv=adv(u,u)
        accel=conv-proj(conv)  # -grad p = (I-Pi) (u.grad)u
        free=b*np.exp(-nu*L*(tf-s))
        # Evolve from tf down to 0. Scalars accumulate forward integrals.
        return np.r_[(-adv(u,test)+nu*L*test).ravel(),
                     -ip(accel,test-free),-ip(accel,free),-ip(accel,test)]
    back=solve_ivp(adjoint,[tf,0],np.r_[b.ravel(),0j,0j,0j],**kw)
    assert back.success
    end=back.y[:,-1]
    pressure,heat,raw=end[-3:].real
    old=ip(start,end[:-3].reshape(3,-1))
    assert abs(pressure)>1e-8 and abs(heat)<1e-12
    assert abs(Y-(P-nu*A))<1e-12 and abs(Y-Z/(2*nu)*(h*h-(h-2*x)**2))<1e-12
    assert abs(old+pressure-h)<1e-8 and abs(pressure-raw)<1e-12
    return dict(n=n,nu=nu,wrong_sign_FAIL=old-pressure-h,shift=shift,tol=tol,Y=Y,P=P,Z=Z,A=A,h=h,old=old,impulse=pressure,
                direct_heat=heat,error=old+pressure-h,div_max=float(abs(np.sum(k*v,axis=0)).max()),
                forward_evals=sol.nfev,back_evals=back.nfev)

if __name__=='__main__':
    rows=[run(8,0.,1e-7),run(8,0.,1e-10),run(12,.137,1e-10),run(12,.137,1e-10,.0001)]
    for k in ('h','old','impulse','Y','Z','P'):
        assert abs(rows[1][k]-rows[2][k])<1e-11
    data=json.dumps(rows,indent=2,allow_nan=False)+'\n'
    print(data)
    if '--write' in sys.argv:
        Path('adjoint.json').write_text(data)
