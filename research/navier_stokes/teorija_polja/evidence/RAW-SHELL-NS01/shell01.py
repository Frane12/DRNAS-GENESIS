"""RAW-SHELL-NS01. Periodic full-operator audit, no R3 inference from finite grids."""
import argparse, hashlib, io, json, math, sys, zipfile
from pathlib import Path
import numpy as np
from scipy import fft


sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'SIGNED-WINDOW65'))
from check65 import HASH, TIMES, RHO, lin_integral

def check(a,b,tol=3e-10):
    e=abs(a-b)
    assert e<=tol*max(1.,abs(a),abs(b)), (a,b)
    return float(e)

class Grid:
    """Even cubic grids, volume means, Fourier coefficients normalized by n**3."""
    def __init__(self,n):
        self.n=n
        r=np.rint(fft.fftfreq(n,1/n))
        self.k=np.array(np.meshgrid(r,r,np.arange(n//2+1),indexing='ij'))
        self.x=(self.k**2).sum(axis=0).astype(np.int32)
        self.safe=np.maximum(self.x,1)
        self.mask=(np.max(np.abs(self.k),axis=0)<n/3)
        self.wt=np.ones(n//2+1)
        self.wt[1:-1]=2
        self.axes=(-3,-2,-1)
    def proj(self,v):
        return (v-self.k*((self.k*v).sum(axis=0)/self.safe))*self.mask
    def inv(self,v):
        return fft.irfftn(v,axes=self.axes,norm='forward',workers=2)
    def hat(self,u):
        return fft.rfftn(u,axes=self.axes,norm='forward',workers=2)
    def nonlin(self,v):
        om=self.inv(1j*np.cross(self.k,v,axis=0))
        return self.proj(self.hat(np.cross(self.inv(v),om,axis=0)))
    def adv(self,v):
        u=self.inv(v)
        return -self.proj(self.hat(sum(u[i]*self.inv(1j*self.k[i]*v) for i in range(3))))
    def shell(self,u,v):
        scalar=((u.conj()*v).real.sum(axis=0)*self.wt)
        return np.bincount(self.x.ravel(),weights=scalar.ravel())
    def evaluate(self,v,nu,Ks,alternate=False):
        N=self.nonlin(v)
        E=self.shell(v,v)/2
        T=self.shell(v,N)
        x=np.arange(len(E),dtype=float)
        assert np.isfinite(E).all() and np.isfinite(T).all()
        de=check(float(T.sum()),0.)
        da=None
        if alternate:
            a=N-self.adv(v)
            da=float(np.sqrt(self.shell(a,a).sum()))
            check(da,0.,1e-8)
        out=[]
        for K in Ks:
            # b has no modes |k| < Q. Integer comparison implements strict support.
            b=v*(self.x.astype(np.int64)**3*64>=K**4)
            Tb=self.shell(b,self.nonlin(b))
            row=radial(E,T,Tb,x,K,nu)
            row.update(energy_defect=de,adv_defect=da)
            out.append(row)
        return out

def radial(E,T,Tb,x,K,nu):
    X=x/(K*K)
    U=np.clip((4*X-1)/3,0,1)
    W=np.clip((X-1)/3,0,1)
    V=W-RHO*U
    A=float(E@W)
    B=float(E@U)
    Z=A-RHO*B
    Jb=float(Tb@V)
    J=float(T@V)
    D=float((2*x*E)@V)
    varB=float((E*U)@((W-A/B)**2)) if B else 0.
    visc=nu*K*K
    variance=6*visc*varB
    P1=J-nu*D+(19/8)*visc*Z
    f=Jb-variance
    # Weighted distribution of radial kinetic energy plus a fixed mass at x=0.
    floor=nu**2/(16*K)
    M=B+floor
    sel=(U*E>0)
    weights=np.r_[floor,(U*E)[sel]]/M
    h=np.r_[0.,W[sel]]
    xx=np.r_[0.,x[sel]]
    p=np.r_[0.,T[sel]/(2*E[sel])]
    r=A/M
    m=floor/M
    check(weights.sum(),1.)
    check(weights@h,r)
    center=weights*(h-r)
    covp=float(center@p)
    covx=float(center@xx)
    vh=float(weights@((h-r)**2))
    gap=covx-K*K*(3*vh+m*r)
    assert gap>=-2e-10*max(1.,covx)
    # Minimize the sign-sensitive bound. Each trial is a valid upper bound,
    # including if bisection loses resolution for nearly empty shells.
    direction=np.sign(h-r)
    mean=float(weights@p)
    def trial(c):
        residual=np.maximum(direction*(p-c),0.)
        return float(weights@(residual**2)),float(weights@(direction*residual))
    c=mean
    dist2,_=trial(mean)
    lo,hi=float(p.min()),float(p.max())
    for i in range(72):
        pivot=lo+(hi-lo)*.5
        val,slope=trial(pivot)
        if val<dist2:c,dist2=pivot,val
        if slope==0 or pivot==lo or pivot==hi:break
        if slope>0:lo=pivot
        else:hi=pivot
    vp=float(weights@((p-mean)**2))
    assert dist2<=vp+1e-10*max(1.,vp)
    qdot=float((W-r*U)@(T-2*nu*x*E))/M
    defect=check(qdot,2*(covp-nu*covx))
    rate=2*visc*m
    cost=dist2/(6*visc)
    margin=cost-rate*r-qdot
    assert margin>=-1e-9*max(1.,abs(qdot),cost)
    # Decompose the slack into nonnegative terms including directional cancellation.
    du=direction*(p-c)
    gain=float(abs(center)@np.maximum(du,0.))
    parts=[2*nu*gap,2*float(abs(center)@np.maximum(-du,0.)),
           2*(math.sqrt(vh*dist2)-gain),
           (math.sqrt(6*visc*vh)-math.sqrt(cost))**2]
    assert min(parts)>-1e-8*max(1.,abs(qdot),cost)
    check(sum(parts),margin,1e-8)
    return dict(K=K,nu=nu,E=float(E.sum()),A=A,B=B,Z=Z,J=J,Jb=Jb,Ja=J-Jb,
                f=f,P0=J-nu*D+(31/32)*visc*Z,P1=P1,variance=variance,
                reserve=J-variance-P1,r=r,rdot=qdot,rate=rate,cost=cost,
                variance_cost=vp/(6*visc),margin=margin,slack=parts,defect=defect)

def archives(root):
    records=[]
    for tag,digest in HASH.items():
        path=root/('ft31j-'+tag+'.zip')
        with path.open('rb') as f:
            assert hashlib.file_digest(f,'sha256').hexdigest()==digest
        with zipfile.ZipFile(path) as z:
            names=sorted(s for s in z.namelist() if s.endswith('.npz'))
            assert len(names)==8
            g=Grid(128 if tag=='n128fine' else 96)
            for j,name in enumerate(names):
                with np.load(io.BytesIO(z.read(name)),allow_pickle=False) as d:
                    n=int(d['n'])
                    nu=float(d['nu'])
                    t=float(d['t'])
                    dt=float(d['dt'])
                    v=d['V']/n**3
                assert n==g.n and abs(t-TIMES[j])<1e-8 and abs(nu-.003)<1e-12
                assert abs(dt-(.0125 if tag=='n96' else .00625))<1e-10
                assert np.max(abs(v-g.proj(v)))<1e-10
                for label,a in [(tag,v)]+([('n128cut96',v*(np.max(abs(g.k),axis=0)<32))] if n==128 else []):
                    rs=g.evaluate(a,nu,[22,23,24,25],alternate=j==3)
                    for r in rs:
                        r.update(tag=label,t=TIMES[j],dt=dt)
                    records.extend(rs)
                print('ARCHIVE',tag,TIMES[j],flush=True)
    return records

def summary(records):
    out=[]
    for tag,K in sorted({(x['tag'],x['K']) for x in records}):
        rr=sorted([x for x in records if x['tag']==tag and x['K']==K],key=lambda x:x['t'])
        ts=np.array([x['t'] for x in rr])
        tau=1/(rr[0]['nu']*K**2)
        lam=(31/32)/tau
        factor=K/rr[0]['nu']**2
        full=[]
        balance=[]
        zs=[x['Z'] for x in rr]
        fs=[x['f'] for x in rr]
        pp=[x['P1'] for x in rr]
        for j,t in enumerate(ts[1:],1):
            t=float(t)
            s=float(ts[j-1])
            kappa=(19/8)/tau
            balance.append(abs(zs[j]-math.exp(-kappa*(t-s))*zs[j-1]-lin_integral(ts,pp,s,t,kappa)))
            if t-tau<ts[0]-1e-12:continue
            start=max(t-tau,float(ts[0]))
            # Check all knots and the exact left endpoint of the interpolant.
            if min(np.interp(start,ts,zs),min(zs[i] for i in range(j+1) if ts[i]>=start))<=0:continue
            full.append(dict(end=t,normalized_signed=factor*lin_integral(ts,fs,start,t,lam)))
        signed_max=max([0.]+[x['normalized_signed'] for x in full]) if full else None
        def integral(key):return float(np.trapezoid([x[key] for x in rr],ts))
        out.append(dict(tag=tag,K=K,n=len(rr),positive=sum(x['Z']>0 for x in rr),
             full=len(full),tau=tau,
             signed_max=signed_max,full_values=full,
             max_balance=max(balance),
             max_ratio_defect=max(x['defect'] for x in rr),min_margin=min(x['margin'] for x in rr),
             Jb_range=[min(x['Jb'] for x in rr),max(x['Jb'] for x in rr)],
             f_range=[min(x['f'] for x in rr),max(x['f'] for x in rr)],
             raw_cost=integral('variance_cost'),one_sided_cost=integral('cost'),
             sigma=integral('rate'),r_change=rr[-1]['r']-rr[0]['r'],r_integral=integral('rdot')))
    return out

def cut_audit(records):
    cmp=[]
    for K in (22,23,24,25):
        for t in TIMES:
            a,b,c=[next(x for x in records if x['tag']==tag and x['t']==t and x['K']==K)
                   for tag in ('n96fine','n128cut96','n128fine')]
            for key in ('Jb','f','Z','rdot'):
                total=c[key]-a[key]
                cut=c[key]-b[key]
                path=b[key]-a[key]
                check(total,cut+path)
                cmp.append(dict(t=t,K=K,key=key,coarse=a[key],restricted=b[key],fine=c[key],
                                total=total,cut=cut,common=path))
    return cmp

def dump(path,d):
    Path(path).write_text(json.dumps(d,indent=2,allow_nan=False)+'\n')

def main():
    a=argparse.ArgumentParser()
    a.add_argument('--root',type=Path,required=True)
    a.add_argument('--out',required=True)
    args=a.parse_args()
    rows=archives(args.root)
    assert len(rows)==128
    s=summary(rows)
    pairs=cut_audit(rows)
    d=dict(scope='periodic FT31-J exploratory replay, cut96 is filtered, no independent trajectory',
           global_R3='OPEN',rows=rows,summary=s,pairs=pairs)
    dump(args.out,d)
    print('SHELL_NS01',len(rows),max(x['defect'] for x in rows),min(x['margin'] for x in rows),flush=True)

if __name__=='__main__':main()
