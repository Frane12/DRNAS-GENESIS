"""Finite-scale attempt to falsify an unconditional per-scale small bound."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'RAW-SHELL-NS01'))
from shell01 import Grid,dump,check,radial
import numpy as np
import argparse

def nested(n,steps,duration=.8):
    g=Grid(n)
    v=np.zeros(g.k.shape,complex)
    # u=(.12 cos(3y+2z),sin(7x),2 cos(5x+5y)), divergence free.
    v[0,0,3,2]=.06
    v[1,7,0,0]=-.5j
    v[1,-7,0,0]=.5j
    v[2,5,5,0]=1.
    v[2,-5,-5,0]=1.
    nu=.01
    dt=duration/steps
    assert 0<dt<=.010000000001 and n>=36 and n%2==0
    results={k:[] for k in (8,16,32)}
    def rhs(a):return g.nonlin(a)-nu*g.x*a
    check(g.shell(v,v).sum()/2,1.2536)
    for i in range(steps+1):
        N=g.nonlin(v)
        E=g.shell(v,v)/2
        T=g.shell(v,N)
        check(T.sum(),0.)
        x=np.arange(len(E),dtype=float)
        if i in (0,steps//2,steps):
            err=N-g.adv(v)
            assert g.shell(err,err).sum()<1e-16
        for k,rr in results.items():
            # Only the full transfer is used. No high-only, donor or fitted term.
            r=radial(E,T,np.zeros_like(T),x,k,nu)
            row={name:r[name] for name in ('E','A','B','r','rdot','cost','rate','defect','margin')}
            if i:assert row['E']<=rr[-1]['E']+1e-12
            row.update(n=n,steps=steps,t=dt*i,K=k)
            rr.append(row)
        if i%20==0 or i==steps:
            print('STEP',n,i,dt*i,[(k,a[-1]['r']) for k,a in results.items()],flush=True)
        if i==steps:break
        k1=N-nu*g.x*v
        k2=rhs(v+dt*k1/2)
        k3=rhs(v+dt*k2/2)
        k4=rhs(v+dt*k3)
        v+=dt*(k1+2*k2+2*k3+k4)/6
    assert np.max(abs(v-g.proj(v)))<1e-10
    report=[]
    for k,rr in results.items():
        t=np.array([r['t'] for r in rr])
        y=np.array([r['r'] for r in rr])
        def hit(h):
            ix=np.flatnonzero(y>=h)
            if not len(ix):return None
            j=int(ix[0])
            assert j>0
            return float(t[j-1]+dt*(h-y[j-1])/(y[j]-y[j-1]))
        peak=int(np.argmax(y))
        report.append(dict(n=n,steps=steps,dt=dt,K=k,t125=hit(.125),t250=hit(.25),
                           peak_at_end=bool(peak==steps),last_r=float(y[-1]),max_r=float(y[peak]),t_max=float(t[peak]),max_A=max(r['A'] for r in rr),
                           e0=rr[0]['E'],e_end=rr[-1]['E'],
                           max_defect=max(r['defect'] for r in rr),min_margin=min(r['margin'] for r in rr)))
    print('NESTED',report,flush=True)
    return dict(report=report,series=results)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('n',type=int)
    p.add_argument('steps',type=int)
    p.add_argument('--duration',type=float,default=.8)
    args=p.parse_args()
    dump(f'nested-{args.n}-{args.steps}.json',nested(args.n,args.steps,args.duration))
