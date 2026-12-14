"""NS04: joint product work split on frozen fields and one crossing prefix.
All numerical values are periodic volume means, not physical R3 bounds.
"""
import argparse, hashlib, io, json, math, sys, zipfile
from pathlib import Path
import numpy as np
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base/'RAW-SHELL-NS01'))
sys.path.insert(0,str(base/'RAW-SHELL-NS03'))
from shell01 import Grid,check,dump,HASH,TIMES
from pair03 import diag,seed

def split(g,v,N,E,T,K,nu,direct=False):
    row=diag(E,T,nu,K)
    floor=nu**2/(16*K);M=row['B']+floor;A=row['A'];s=row['s'];P=row['P']
    w=A/(A+floor/2);d=s*(1-w);x=np.arange(len(E),dtype=float)
    U,W,H=[np.clip((x/z**2-1)/3,0.,1.) for z in (K/2,K,2*K)]
    G=w*H+d*W-P*U
    # Q=K0^(3/5)*K^(2/5), K0=1/2. Strict integer cutoff: 64*x^5<K^4.
    Q=(K*K/8)**.2
    assert Q<=K/4+1e-12
    j=0
    while 64*(j+1)**5<K**4:j+=1
    assert 64*j**5<K**4 and 64*(j+1)**5>=K**4
    a=v*(g.x<=j);b=v-a
    Nb=g.nonlin(b);Tb=g.shell(b,Nb)
    J=float(G@T);Jb=float(G@Tb);Ja=J-Jb
    check(float(Tb.sum()),0.)
    ec=check(Jb,float((G-(w+d-P))@Tb))
    # Smooth bounded multiplier commutator; periodic Fourier gradient sum.
    La=float(np.sum(np.sqrt(g.x)*np.sqrt(np.sum(np.abs(a)**2,axis=0))*g.wt))
    buf=v*(g.x>=(K/2-Q)**2)
    tail=float(g.shell(buf,buf).sum())
    cap=(20/3)*La*tail
    assert abs(Ja)<=cap+1e-9*max(1.,cap)
    # Distinguish true remote work from the complement of two nonlinear evaluations.
    ed=None
    if direct:
        ua=g.inv(a);uv=g.inv(v)
        cross=-g.proj(g.hat(sum(ua[i]*g.inv(1j*g.k[i]*v)+uv[i]*g.inv(1j*g.k[i]*a) for i in range(3))))
        ed=check(Ja,float(G@g.shell(v,cross)))
        Naa=g.nonlin(a)
        check(float(G@g.shell(v,Naa)),0.)
        check(float(np.sqrt(g.shell(N-g.adv(v),N-g.adv(v)).sum())),0.,1e-8)
    diss=row['gap']+row['damping']
    high=Jb/M-diss
    error=check(row['dp'],Ja/M+high)
    return dict(**row,Q=Q,Ja=Ja,Jb=Jb,remote=Ja/M,remote_abs_cap=cap/M,
                high_signed=high,diss=diss,normalized_work=J/M,
                split_defect=error,complement_defect=ec,direct_defect=ed,
                E_total=float(E.sum()))

def passage(rows):
    # First upward hit of 1/5 after a last hit of 1/10; interpolate P and
    # integrate stored signed terms by trapezoids. Not an interval certificate.
    t=np.array([r['t'] for r in rows]);P=np.array([r['P'] for r in rows])
    out=dict(max_P=float(P.max()),t_max=float(t[P.argmax()]),crossing=None)
    def cross(i,target):
        return float(t[i-1]+(t[i]-t[i-1])*(target-P[i-1])/(P[i]-P[i-1]))
    for i in range(1,len(P)):
        if P[i]>=.2 and P[i-1]<.2:
            end=cross(i,.2)
            js=[j for j in range(1,i+1) if P[j-1]<=.1 and P[j]>.1]
            if not js:break
            start=cross(js[-1],.1)
            knots=np.array([start]+[float(v) for v in t if start<v<end]+[end])
            def integrate(key,absolute=False,positive=False):
                v=np.interp(knots,t,[r[key] for r in rows])
                if absolute:v=abs(v)
                if positive:v=np.maximum(v,0.)
                return float(np.trapezoid(v,knots))
            z=dict(start=start,end=end,remote_signed=integrate('remote'),
                remote_abs=integrate('remote',absolute=True),remote_cap=integrate('remote_abs_cap'),
                high_signed=integrate('high_signed'),high_positive=integrate('high_signed',positive=True),
                normalized_work_positive=integrate('normalized_work',positive=True),
                viscous=integrate('diss'),dp=integrate('dp'))
            z['balance_defect']=abs(z['remote_signed']+z['high_signed']-.1)
            out['crossing']=z;break
    return out

def archive(root):
    rows=[]
    for tag,digest in HASH.items():
        path=root/('ft31j-'+tag+'.zip')
        with path.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==digest
        with zipfile.ZipFile(path) as z:
            names=sorted(s for s in z.namelist() if s.endswith('.npz'))
            assert len(names)==8
            g=Grid(128 if tag=='n128fine' else 96)
            for i,name in enumerate(names):
                with np.load(io.BytesIO(z.read(name)),allow_pickle=False) as dat:
                    n=int(dat['n']);nu=float(dat['nu']);t=float(dat['t']);v=dat['V']/n**3
                assert n==g.n and abs(t-TIMES[i])<1e-8 and abs(nu-.003)<1e-12
                assert np.max(abs(v-g.proj(v)))<1e-10
                N=g.nonlin(v);E=g.shell(v,v)/2;T=g.shell(v,N)
                for K in (8,16,32):
                    rows.append(dict(tag=tag,t=t,n=n,nu=nu,**split(g,v,N,E,T,K,nu,direct=i==3)))
                print('NS04_ARCHIVE',tag,t,flush=True)
    assert len(rows)==72
    groups=[]
    for tag in HASH:
        for K in (8,16,32):
            rs=sorted([r for r in rows if r['tag']==tag and r['k']==K],key=lambda r:r['t'])
            groups.append(dict(tag=tag,K=K,**passage(rs),
              max_remote=max(abs(r['remote']) for r in rs),
              max_high=max(abs(r['high_signed']) for r in rs),
              min_high=min(r['high_signed'] for r in rs)))
    pairs=[]
    for label,ta,tb in [('temporal','n96','n96fine'),('spatial','n96fine','n128fine')]:
        for K in (8,16,32):
            x=[r for r in rows if r['tag']==ta and r['k']==K]
            y=[r for r in rows if r['tag']==tb and r['k']==K]
            assert len(x)==len(y)==8
            pairs.append(dict(kind=label,K=K,metrics={key:dict(max_abs=max(abs(a[key]-b[key]) for a,b in zip(x,y)),
                max_symmetric_rel=max(abs(a[key]-b[key])/max(abs(a[key]),abs(b[key]),1e-12) for a,b in zip(x,y)),
                sign_flips=sum(a[key]*b[key]<0 and min(abs(a[key]),abs(b[key]))>1e-10 for a,b in zip(x,y))) for key in ('P','remote','high_signed','diss')}))
    return dict(rows=rows,groups=groups,paired=pairs,max_identity=max(r['split_defect'] for r in rows),
                scope='24 archived T3 fields; sampled interpolation, not a certified passage or R3 bound')

def stress(n,steps):
    g=Grid(n);v=seed(g,'overlap');nu=.003;end=.8;dt=end/steps
    assert dt<=.0100000001
    def rhs(a):return g.nonlin(a)-nu*g.x*a
    rows=[];prev=1.2536
    for i in range(steps+1):
        N=g.nonlin(v);E=g.shell(v,v)/2;T=g.shell(v,N)
        check(float(T.sum()),0.)
        e=float(E.sum());assert e<=prev+1e-12;prev=e
        rows.append(dict(t=i*dt,n=n,nu=nu,**split(g,v,N,E,T,8,nu,direct=i in (0,steps//2,steps))))
        if i%20==0:print('NS04_STRESS',n,i,rows[-1]['P'],flush=True)
        if i==steps:break
        k1=N-nu*g.x*v;k2=rhs(v+dt*k1/2);k3=rhs(v+dt*k2/2);k4=rhs(v+dt*k3)
        v+=dt*(k1+2*k2+2*k3+k4)/6
    assert np.max(abs(v-g.proj(v)))<1e-10
    s=passage(rows)
    return dict(n=n,steps=steps,dt=dt,nu=nu,T=end,summary=s,rows=rows,
                max_identity=max(r['split_defect'] for r in rows),
                scope='targeted overlap prefix; full periodic Galerkin RK4, sampled crossing only')

if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--root',type=Path);a.add_argument('--n',type=int);a.add_argument('--steps',type=int);a.add_argument('--out',required=True);v=a.parse_args()
    o=archive(v.root) if v.root else stress(v.n,v.steps)
    o['global_R3']='OPEN';o['uniform_high_signed_work']='OPEN'
    dump(v.out,o)
    print('NS04_FINAL',json.dumps({k:x for k,x in o.items() if k!='rows'}),flush=True)
