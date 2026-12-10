"""Decompose the enstrophy-weighted stretching rate and the Galerkin projection correction."""
import argparse
import csv
import hashlib
from pathlib import Path
import numpy as np
from scipy import fft
from budget import budget, prolong


def split(U,nu,nl,g,m):
    n=U.shape[1];q=g['q'];K=g['K']
    def grad(X,K,ir):
        return np.stack([ir(1j*kj*X) for kj in K],axis=1)
    def curl(A):return np.stack([A[(i+2)%3,(i+1)%3]-A[(i+1)%3,(i+2)%3] for i in range(3)])
    # Cubic Galerkin contraction is exact on the strict two-thirds support.
    A=grad(U,K,g['ir']);om=curl(A);stretch=np.einsum('ij...,j...->i...',A,om)
    rate=grad(nl-nu*q*U,K,g['ir'])
    wdot_n=(2*np.mean(np.sum(curl(rate)*stretch,axis=0))+
            np.mean(np.einsum('i...,ij...,j...->...',om,rate,om)))
    del A,om,stretch,rate
    full=budget(U,nu);Z,Q,W=(full[k] for k in ('Z','Q','W'))
    a=W/(2*Z);zd=W-nu*Q
    adot=(full['Wdot']-W*zd/Z)/(2*Z);projection=(wdot_n-full['Wdot'])/(2*Z)
    field=prolong(U,n,m)
    k=fft.fftfreq(m,1/m);K=(k[:,None,None],k[None,:,None],fft.rfftfreq(m,1/m)[None,None,:])
    q=sum(kj*kj for kj in K)
    def ir(x):return fft.irfftn(x,s=(m,)*3,axes=(-3,-2,-1),workers=2)
    A=grad(field,K,ir);om=curl(A);S=(A+A.swapaxes(0,1))/2;del A
    so=np.einsum('ij...,j...->i...',S,om)
    norm2=np.sum(om**2,axis=0);work=np.sum(om*so,axis=0)
    alpha=np.divide(work,norm2,out=np.zeros_like(work),where=norm2>0)
    lap=grad(-q*field,K,ir);lom=curl(lap);vis_weight=np.sum(om*lom,axis=0)
    variance=2*np.mean(norm2*(alpha-a)**2)/(2*Z)
    covariance=nu*np.mean((alpha-a)*vis_weight)/Z
    # Compute D_t alpha independently; weighted products avoid dividing by |omega| at a zero.
    tilting=(np.sum(so*(so+nu*lom),axis=0)-alpha*(work+nu*vis_weight))
    visc_strain=np.einsum('i...,ij...,j...->...',om,lap,om)
    material=(2*np.mean(tilting)-full['B']-full['P']+nu*np.mean(visc_strain))/(2*Z)
    assert abs(adot-material-variance-covariance)<1.e-9*(1+abs(adot)+variance+abs(covariance))
    return dict(padding=m,Z=Z,a=a,material=material,twice_variance=variance,viscous_covariance=covariance,
                galerkin_correction=projection,adot_pde=adot,adot_galerkin=adot+projection,
                pressure_term=-full['P']/(2*Z),db_energy_time=(adot-a*zd/Z)/Z**2)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('driver',type=Path);parser.add_argument('source',type=Path);parser.add_argument('out',type=Path)
    parser.add_argument('--nu',type=float,required=True);parser.add_argument('--n',type=int,default=64)
    args=parser.parse_args();n=args.n;nu=args.nu;dt=.002 if n==64 else .00125
    src=args.driver.read_text()
    assert hashlib.sha256(src.encode()).hexdigest()=='14d7ca3156144492241f60749d0ecf71cfc2c2a04191330c49ae7c73ef7a8dbc'
    helpers={};exec(src.split('p=argparse.ArgumentParser(description=__doc__)')[0],helpers)
    g=helpers['load_field'](args.source,n,False,args.out.parent);q=g['q'];U=g['U']
    def rhs(X):
        N,v=g['nonlinear'](X)
        assert v*dt*n/(2*np.pi)<.75
        return N-nu*q*X
    target={round(t/dt) for t in (0.,1.1,1.25,1.3,1.5)}
    with args.out.open('w') as stream:
        writer=None
        for j in range(max(target)+1):
            nl,v=g['nonlinear'](U);assert v*dt*n/(2*np.pi)<.75
            if j in target:
                for m in (3*n//2,2*n):
                    row=dict(t=j*dt,**split(U,nu,nl,g,m))
                    if writer is None:writer=csv.DictWriter(stream,fieldnames=row);writer.writeheader()
                    writer.writerow(row)
                stream.flush()
            if j==max(target):break
            k1=nl-nu*q*U;k2=rhs(U+dt*k1/2);k3=rhs(U+dt*k2/2);k4=rhs(U+dt*k3)
            U=g['project'](U+dt*(k1+2*k2+2*k3+k4)/6)


if __name__=='__main__':
    main()
