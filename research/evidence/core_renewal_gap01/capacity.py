"""Coherent quadratic vorticity forcing with the exact compatible-strain projection."""
import math
import numpy as np
from scipy import fft
from budget import prolong, budget


def probe(U, nu, Z0, Q0, normalization):
    n=U.shape[1]
    m=3*n//2
    field=prolong(U,n,m)
    k=fft.fftfreq(m,1/m)
    K=(k[:,None,None],k[None,:,None],fft.rfftfreq(m,1/m)[None,None,:])
    q=sum(v*v for v in K)
    safe=np.where(q>0,q,1.)
    root=np.sqrt(safe)
    unit=[ki/root for ki in K]
    axes=(-3,-2,-1)
    def ft(x): return fft.rfftn(x,axes=axes,workers=2)
    def ir(x): return fft.irfftn(x,s=(m,)*3,axes=axes,workers=2)
    om_hat=np.stack([1j*(K[(i+1)%3]*field[(i+2)%3]-K[(i+2)%3]*field[(i+1)%3]) for i in range(3)])
    om=ir(om_hat)
    weight=np.full(m//2+1,2.);weight[0]=1.
    if m%2==0:weight[-1]=1.
    factor=weight/m**6
    power=np.sum(abs(om_hat)**2,axis=0)*factor
    z=.5*float(power.sum())
    Q=float(np.sum(q*power))
    # Fixed-volume densities are used throughout; conversion leaves the cutoff ratio unchanged.
    z0=Z0/normalization
    q0=Q0/normalization
    radius=2*(z/z0)**(1/3)
    cutoff=2**math.floor(math.log2(radius)+1e-12)
    high=q>cutoff**2
    qh=float(np.sum(q*power,where=high))
    ql=Q-qh
    an=np.stack([sum(unit[j]*ft(om[i]*om[j]) for j in range(3)) for i in range(3)])
    norm=sum(unit[j]*an[j] for j in range(3))
    v=an-np.stack([nj*norm for nj in unit])
    stress2=float(np.sum(2*np.sum(abs(v)**2,axis=0)/safe*factor,where=high))
    wh=float(np.sum(np.real(np.sum(1j*root*field*np.conj(v),axis=0))*factor,where=high))
    independent=0.
    for j in range(3):
        du=ir(1j*K[j]*field*high)
        independent+=np.mean(om[j]*np.sum(du*om,axis=0))
    assert np.isclose(wh,independent,atol=1.e-10,rtol=1.e-10)
    norm_product=math.sqrt(qh*stress2/2)
    cos=wh/norm_product if norm_product else 0.
    upper=stress2/(8*nu)-nu*ql
    aligned_upper=stress2*max(cos,0.)**2/(8*nu)-nu*ql
    assert abs(cos)<1+1e-10 and (wh-nu*Q)<=aligned_upper+1.e-9*(1+abs(upper))
    spatial=dict(cutoff=cutoff,Z=z,Q=Q,Qh=qh,D2=stress2,alignment=cos,high_rate=(wh-nu*Q)/z,
                 cap_rate=upper/z,aligned_cap_rate=aligned_upper/z)
    del field,om_hat,om,an,v,unit,du
    b=budget(U,nu)
    assert np.isclose(b['Z'],z,rtol=1.e-11) and np.isclose(b['Q'],Q,rtol=1.e-11)
    tau=z0/(nu*q0)
    wplus=max(0.,b['W'])
    F=1+(z/z0)**2+(tau*wplus/z0)**2
    coef=2*(z*b['W']+tau**2*wplus*b['Wdot'])/(z*z0*z0*F)
    return dict(**spatial,W=b['W'],B=b['B'],P=b['P'],Wdot=b['Wdot'],C_required=coef,F=F,
                P_over_B=b['P']/b['B'] if b['B'] else 0.,pressure_identity_error=b['identity_error'])
