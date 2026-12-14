"""Finite-scale attempt to falsify an unconditional per-scale small bound."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'RAW-SHELL-NS01'))
from shell01 import Grid,dump,check
import numpy as np
import argparse

def crossing(n,steps):
    g=Grid(n)
    v=np.zeros(g.k.shape,complex)
    # u=(.12 cos(3y+2z),sin(7x),2 cos(5x+5y)), divergence free.
    v[0,0,3,2]=.06
    v[1,7,0,0]=-.5j
    v[1,-7,0,0]=.5j
    v[2,5,5,0]=1.
    v[2,-5,-5,0]=1.
    nu=.01
    dt=.6/steps
    rr=[]
    def rhs(a):return g.nonlin(a)-nu*g.x*a
    check(g.shell(v,v).sum()/2,1.2536)
    for i in range(steps+1):
        row=g.evaluate(v,nu,[8],alternate=i in (0,steps//2,steps))[0]
        if i:assert row['E']<=rr[-1]['E']+1e-12
        row.update(n=n,steps=steps,t=dt*i)
        rr.append(row)
        if i==steps:break
        k1=rhs(v)
        k2=rhs(v+dt*k1/2)
        k3=rhs(v+dt*k2/2)
        k4=rhs(v+dt*k3)
        v+=dt*(k1+2*k2+2*k3+k4)/6
    assert np.max(abs(v-g.proj(v)))<1e-10
    result=dict(n=n,steps=steps,dt=dt,r0=rr[0]['r'],r_max=max(r['r'] for r in rr),
                e0=rr[0]['E'],e_end=rr[-1]['E'],max_defect=max(r['defect'] for r in rr),
                min_margin=min(r['margin'] for r in rr),crossing=None)
    def hit(i,h):
        y0,y1=rr[i]['r'],rr[i+1]['r']
        return dt*(i+(h-y0)/(y1-y0))
    hi=next((i for i in range(steps) if rr[i]['r']<.25<=rr[i+1]['r']),None)
    if hi is not None:
        lo=max(i for i in range(hi+1) if rr[i]['r']<.125<=rr[i+1]['r'])
        a,b=hit(lo,.125),hit(hi,.25)
        ts=np.array([r['t'] for r in rr])
        s=np.r_[a,ts[(a<ts)&(ts<b)],b]
        def integral(ys):return float(np.trapezoid(np.interp(s,ts,ys),s))
        result['crossing']=dict(t125=a,t250=b,source=integral([r['cost'] for r in rr]),
             increase_bound=integral([max(0.,r['cost']-r['rate']*r['r']) for r in rr]),
             rdot_integral=integral([r['rdot'] for r in rr]))
    print('CROSS',result,flush=True)
    return dict(result=result,rows=rr)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('n',type=int)
    p.add_argument('steps',type=int)
    args=p.parse_args()
    dump(f'cross-{args.n}-{args.steps}.json',crossing(args.n,args.steps))
