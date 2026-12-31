"""3D real-space products on padded grids, independent DOP853 evolution.
Keep the Galerkin remainder when testing p=3. nu=1 in scaled periodic box."""
import os
for v in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[v]='1'
import numpy as np
from scipy.integrate import solve_ivp
from scipy.fft import fftn,ifftn
from pathlib import Path
import json
def run(N,eps):
    a=eps**.25
    m=4*N+1
    modes=np.indices([2*N+1]*3).reshape(3,-1)-N
    k=modes*np.array([[eps],[1],[1]])
    ksq=(k*k).sum(axis=0)
    def grid(c,M=m):
        y=np.zeros((*c.shape[:-1],M,M,M),complex)
        y[(...,)+tuple(modes)]=c
        return ifftn(y,axes=(-3,-2,-1),norm="forward").real
    def coeff(u):
        return fftn(u,axes=(-3,-2,-1),norm="forward")[(...,)+tuple(modes)]
    def dot(u,v):return (u*v).sum(axis=0)
    def ad(u,v):
        # conservative divergence in Fourier space
        tensor=coeff(grid(v)[:,None]*grid(u)[None,:])
        return (1j*k[None,:,:]*tensor).sum(axis=1)
    def b(c):
        return -k*dot(k,c)/np.where(ksq>0,ksq,1)
    def rhs(t,U):
        u=U.reshape(k.shape)
        c=ad(u,u)
        return (-ksq*u-c-b(c)).ravel()
    x,y,z=np.indices([m]*3)*2*np.pi/m
    p=coeff(np.array([np.cos(x)*np.cos(y)*np.cos(z),np.cos(x+y)*np.cos(z)]))
    u0=a*1j*np.array([dot(k[1:],p),-k[0]*p[0],-k[0]*p[1]])
    u0[np.abs(u0)<1e-14]=0.
    res=solve_ivp(rhs,(0,.5),u0.ravel(),method='DOP853',t_eval=np.linspace(0,.5,6),rtol=2e-11,atol=2e-14)
    assert res.success
    rows=[]
    for t,U in zip(res.t,res.y.T):
        u=U.reshape(k.shape)
        c=ad(u,u)
        grad=b(c)
        ut=rhs(t,U).reshape(k.shape)
        bt=b(ad(ut,u)+ad(u,ut))
        h=bt+ad(u,grad)+ksq*grad
        v,d,g,gt=map(grid,(u,ut,grad,bt))
        jprime=-np.mean(2*dot(v,d)*dot(v,g)+dot(v,v)*(dot(d,g)+dot(v,gt)))
        en=abs(np.vdot(u,ut+ksq*u))
        div=np.linalg.norm(dot(k,u))
        assert en<1.e-12 and div<1.e-12
        vals=dict(t=t,b=np.linalg.norm(grad),Lb=np.linalg.norm(h),
                  w=np.linalg.norm(u-np.exp(-ksq*t)*u0),J4prime=jprime,
                  energy_error=en,div_error=div)
        if abs(t-.2)<1e-9:
            # L3' + D - J3 = <q,(I-P_N)c>. Also record quadrature defect from
            # integrating q dot advection and the non-polynomial viscous terms.
            for M in ((48,80,128) if N==3 and eps==.25 else (48,80)):
                V=grid(u,M); r=np.sqrt(dot(V,V)); q=V*r
                G=grid(1j*u[:,None,:]*k[None,:,:],M)
                adv=(G*V[None,...]).sum(axis=1)
                dr=np.divide((V[:,None,...]*G).sum(axis=0),r,out=np.zeros_like(V),where=r>0)
                D=np.mean(r*((G*G).sum(axis=(0,1))+dot(dr,dr)))
                J=-np.mean(dot(q,grid(grad,M)))
                Lp=np.mean(dot(q,grid(ut,M)))
                extra=np.mean(dot(q,adv-grid(c,M)))
                Dlap=np.mean(dot(q,grid(ksq*u,M)))
                addef=np.mean(dot(q,adv))
                assert abs(Lp+Dlap-J-extra+addef)<5e-14
                vals['moment'+str(M)]=dict(Lprime=Lp,D=D,J3=J,tail=extra,error=Lp+D-J-extra,
                                             Dlap=Dlap,lapdef=Lp+Dlap-J-extra,advdef=addef)
        rows.append(vals)
    return dict(N=N,eps=eps,rows=rows)
if __name__=="__main__":
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(max_workers=3) as pool:
        jobs=[pool.submit(run,n,eps) for n in (2,3,5) for eps in (.5,.25,.125,.0625)]
        results=[j.result() for j in jobs]
    for c in results:
        r=c["rows"]
        print(c["N"],c["eps"],*[max(v[k] for v in r) for k in ("b","Lb","w")],r[0]['J4prime'],r[2]['moment80'])
    Path('three_d.json').write_text(json.dumps(results,indent=2))
