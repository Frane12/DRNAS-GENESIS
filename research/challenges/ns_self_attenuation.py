#!/usr/bin/env python3
"""Unforced periodic NS3D: signed strain and dissipation diagnostics.
Finite Galerkin experiments, NOT continuum certificates. IRS datum matches
DRNAS_IRS_19_TEMPORAL.json case 0 on research/irs32-integral-certified.
Ball-average split of strain, exact for the trigonometric reference, is
not an assertion that the remainder is universally negative.
"""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.fft import fftn,ifftn

def run(n,dt,case,end=.30):
    x=np.arange(n)*2*np.pi/n
    X,Y,Z=np.meshgrid(x,x,x,indexing='ij')
    k=np.rint(np.fft.fftfreq(n)*n).astype(int)
    K=np.array(np.meshgrid(k,k,k,indexing='ij'))
    q=np.sum(K*K,axis=0)
    km=np.max(abs(K),axis=0)
    cut=(n-1)//3
    mask=km<=cut
    inv=np.divide(1.,q,out=np.zeros_like(q,dtype=float),where=q>0)
    ax=(1,2,3)
    ft=lambda a:fftn(a,axes=ax,norm='forward')
    it=lambda a:ifftn(a,axes=ax,norm='forward').real
    cross=lambda a,b:np.cross(a,b,axisa=0,axisb=0,axisc=0)
    proj=lambda h:(h-K*np.sum(K*h,axis=0)*inv)*mask
    inner=lambda a,b:float(np.sum((a.conj()*b).real))
    amp=16. if case!='small' else 16./256
    eps=0. if case=='planar' else amp/16
    v=np.array([amp*np.sin(Y)+eps*np.sin(Z),np.zeros_like(X),
                amp*(np.sin(X)-np.sin(X+Y))])
    if case=='shear':
        v=np.array([amp*np.sin(Y),np.zeros_like(X),np.zeros_like(X)])
    if case=='reverse':
        v=-v
    h=proj(ft(v)); h0=h.copy()
    def rhs(h):
        b=proj(ft(cross(it(h),it(1j*cross(K,h)))))
        return b-q*h,np.array([inner(h,q*h),inner(q*h,b),
                               inner(q*h,q*h)]),b
    def diag(t,h):
        w=1j*cross(K,h); om=it(w)
        r=np.sqrt(np.sum(om*om,axis=0))
        idx=np.unravel_index(np.argmax(r),r.shape)
        xi=om[(slice(None),)+idx]/r[idx]
        grad=np.array([it(1j*K[j]*h) for j in range(3)])
        at=lambda a:a[(slice(None),)+idx]
        point=np.array([at(g) for g in grad])
        stretch=float(xi@point@xi)
        wg=np.array([at(it(1j*K[j]*w)) for j in range(3)])
        direction=max(0.,float(np.sum(wg*wg)-np.sum((wg@xi)**2)))/r[idx]**2
        lap=float(xi@at(it(-q*w))/r[idx])
        diffusion=lap+direction
        splits={}
        for R in (.25,.5,1.):
            s=R*np.sqrt(q); m=np.ones_like(s); good=s>0
            m[good]=3*(np.sin(s[good])-s[good]*np.cos(s[good]))/s[good]**3
            avg=np.array([at(it(1j*K[j]*h*m)) for j in range(3)])
            avg2=np.array([at(it(1j*K[j]*h*(1-s*s/10))) for j in range(3)])
            far=float(xi@avg@xi)
            splits[str(R)]=dict(remainder=stretch-far,ball_average=far,
                                taylor2_error=abs(float(xi@avg2@xi)-far))
        _,bud,b=rhs(h)
        P,D=float(bud[1]),float(bud[2])
        direct=float(np.mean(sum(om[j]*np.sum(om*grad[j],axis=0) for j in range(3))))
        bands=[]
        for lo,hi in [(0,2),(2,4),(4,8),(8,cut+1)]:
            if hi<=lo:continue
            f=(km>=lo)&(km<hi)
            bands.append(dict(lo=lo,hi=hi,production=inner(q*h*f,b),
                              dissipation=inner(q*h*f,q*h)))
        return dict(t=t,E=inner(h,h)/2,Z=inner(h,q*h)/2,
                    omega_max=float(r[idx]),P=P,D=D,stretch=stretch,
                    direction_loss=direction,diffusion_r=diffusion,
                    net=stretch+lap,splits=splits,bands=bands,
                    P_error=abs(P-direct),
                    div=float(np.max(abs(np.sum(K*h,axis=0)))),
                    tail_fraction=inner(h*(km>max(1,cut-2)),q*h)/max(inner(h,q*h),1e-300))
    times=sorted(set(t for t in [0.,.05,.096,.106,.12,.146,.18,.2,.25,end] if 0<=t<=end))
    t=0.; budget=np.zeros(3); rows=[diag(t,h)]
    for target in times[1:]:
        while t<target-1e-13:
            d=min(dt,target-t)
            a,ba,_=rhs(h); b,bb,_=rhs(h+d*a/2)
            c,bc,_=rhs(h+d*b/2); e,be,_=rhs(h+d*c)
            h=proj(h+d*(a+2*b+2*c+e)/6)
            budget+=d*(ba+2*bb+2*bc+be)/6
            t+=d
        row=diag(target,h)
        row['energy_balance_error']=abs(row['E']-rows[0]['E']+budget[0])
        row['enstrophy_balance_error']=abs(row['Z']-rows[0]['Z']-budget[1]+budget[2])
        rows.append(row)
    if case=='shear':
        assert np.max(abs(h-h0*np.exp(-end)))<1e-7
    assert max(r['P_error'] for r in rows)<1e-8*max(1.,max(abs(r['P']) for r in rows))
    assert max(r['div'] for r in rows)<1e-9
    for r in rows:
        assert abs(sum(b['production'] for b in r['bands'])-r['P'])<1e-8*max(1.,abs(r['P']))
        assert abs(sum(b['dissipation'] for b in r['bands'])-r['D'])<1e-8*max(1.,r['D'])
    return dict(case=case,N=n,dt=dt,nu=1,rows=rows,
                scope='finite Galerkin diagnostic; no certified continuum extension',
                universal_regularity='UNKNOWN',registered_nhc_certificate=False)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--case',choices=['irs','planar','shear','small','reverse'],default='irs')
    p.add_argument('--n',type=int,default=24)
    p.add_argument('--dt',type=float,default=.001)
    p.add_argument('--end',type=float,default=.3)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    r=run(a.n,a.dt,a.case,a.end)
    (a.out/'summary.json').write_text(json.dumps(r,indent=2,allow_nan=False))
    for row in r['rows']:
        print('NS_SELF_ROW '+json.dumps(row,allow_nan=False),flush=True)
    print('NS_SELF_SUMMARY '+json.dumps({k:v for k,v in r.items() if k!='rows'}),flush=True)
if __name__=='__main__':main()
