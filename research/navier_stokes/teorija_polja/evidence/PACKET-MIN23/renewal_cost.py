"""MIN23: disjoint shell renewal cost, coherence and viscous clock on unforced 3D periodic Galerkin NS."""
import argparse,json,math,sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'PACKET-MIN14'))
from split import setup,moments

def main(a):
    g,v=setup(a.n,a.kind,a.seed)
    rad=np.sqrt(g.k2)
    ks=[2**i for i in range(int(np.floor(np.log2(rad[g.mask].max())))+1)]
    masks=[(rad>=K)&(rad<2*K)&g.mask for K in ks]
    assert np.array_equal(np.sum(masks,axis=0),((rad>=1)&g.mask).astype(int))
    nu=a.nu;K=np.array(ks,dtype=float);t=0.;steps=0
    N=g.N(v); prev=moments(g,v,N,masks); e0=g.ip(v,v)/2
    ledger=np.zeros_like(prev); pos=np.zeros(len(K)); occ=np.zeros(len(K))
    episodes=[]; events=[]; trace=[]; active=[None]*len(K)
    a.out.mkdir(parents=True,exist_ok=True)
    def coh(v,N):
        u=g.inv(v); cs=[]
        for m in masks:
            uk=v*m; r=np.zeros_like(u)
            for j in range(3): r+=u[j]*g.inv(1j*g.k[j]*uk)
            W=g.proj(g.F(r)); V=N+W
            S=g.ip(W,W); U=g.ip(V,V)
            cs.append(float(np.clip(g.ip(W,V)/math.sqrt(S*U),-1,1)) if min(S,U)>1e-22*max(1.,g.ip(N,N)) else None)
        return cs
    c=coh(v,N)
    def H(m): return m[:,2]-nu*m[:,1]
    def begin(i,time,energy,coherence,censored=False):
        return dict(K=ks[i],t0=time,E0=energy,c0=coherence,left_censored=censored,D=0.,input=0.,clock=0.,min_c=coherence,max_c=coherence)
    for i,h in enumerate(H(prev)):
        if h>0:active[i]=begin(i,0.,float(prev[i,0]),c[i],True)
    def report():
        E=g.ip(v,v)/2
        global_def=E-e0+nu*float(ledger[:,1].sum())
        row=dict(t=t,steps=steps,E=E,global_defect=global_def,shells=[dict(K=k,E=float(prev[i,0]),H=float(H(prev)[i]),J=float(prev[i,2]),D=float(nu*ledger[i,1]),normalized_D=float(k*nu*ledger[i,1]/nu**2),clock=float(nu*k*k*t),positive_time=float(pos[i]),threshold_occupancy=float(occ[i]),c=c[i]) for i,k in enumerate(ks)])
        trace.append(row); print(json.dumps(row),flush=True)
    report()
    while t<a.T-1e-12:
        u=g.inv(v); vmax=float(np.max(np.sqrt(np.sum(u*u,axis=0))))
        dt=min(a.dt,a.T-t,a.cfl*(2*np.pi/a.n)/max(vmax,1e-15),.3/max(nu*float(g.k2[g.mask].max()),1e-15))
        if dt<1e-10:raise RuntimeError('step budget exhausted')
        f1=N-nu*g.k2*v
        v2=v+dt*f1/2; N2=g.N(v2); f2=N2-nu*g.k2*v2
        v3=v+dt*f2/2; N3=g.N(v3); f3=N3-nu*g.k2*v3
        v4=v+dt*f3; N4=g.N(v4); f4=N4-nu*g.k2*v4
        m2=moments(g,v2,N2,masks);m3=moments(g,v3,N3,masks);m4=moments(g,v4,N4,masks)
        ledger+=dt*(prev+2*m2+2*m3+m4)/6
        v=g.proj(v+dt*(f1+2*f2+2*f3+f4)/6);N=g.N(v)
        now=moments(g,v,N,masks);cn=coh(v,N)
        assert np.isfinite(v).all()
        assert abs(float(now[:,2].sum()))<1e-8*max(1.,float(abs(now[:,2]).sum()))
        h0=H(prev);h1=H(now)
        for i,k in enumerate(ks):
            # Piecewise-linear endpoint reconstruction, NOT certified event times.
            a0,b0=float(h0[i]),float(h1[i])
            lo,hi=0.,1.
            if a0<=0 and b0<=0:hi=0.
            elif a0<=0<b0:lo=-a0/(b0-a0)
            elif b0<=0<a0:hi=a0/(a0-b0)
            def interp(x,y,s): return float(x+(y-x)*s)
            def ci(s):return interp(c[i],cn[i],s) if c[i] is not None and cn[i] is not None else None
            if (a0<=0<b0) or (b0<=0<a0):
                frac=lo if b0>0 else hi
                events.append(dict(K=k,direction='up' if b0>0 else 'down',t_left=t,t_right=t+dt,t_linear=t+dt*frac,c_left=c[i],c_right=cn[i],H_left=a0,H_right=b0))
            if hi>lo:
                if active[i] is None:active[i]=begin(i,t+dt*lo,interp(prev[i,0],now[i,0],lo),ci(lo))
                q=active[i];dur=dt*(hi-lo)
                q['D']+=nu*dur*(interp(prev[i,1],now[i,1],lo)+interp(prev[i,1],now[i,1],hi))/2
                q['input']+=dur*(interp(prev[i,2],now[i,2],lo)+interp(prev[i,2],now[i,2],hi))/2
                q['clock']+=nu*k*k*dur;pos[i]+=dur
                for z in (ci(lo),ci(hi)):
                    if z is not None:
                        q['min_c']=z if q['min_c'] is None else min(z,q['min_c'])
                        q['max_c']=z if q['max_c'] is None else max(z,q['max_c'])
                if b0<=0:
                    q.update(t1=t+dt*hi,E1=interp(prev[i,0],now[i,0],hi),c1=ci(hi),right_censored=False);episodes.append(q);active[i]=None
            # Occupancy at a candidate critical-amplitude threshold, not a necessity theorem.
            threshold=a.alpha*nu**2/k
            x,y=prev[i,0]-threshold,now[i,0]-threshold
            fraction=1. if min(x,y)>=0 else 0. if max(x,y)<=0 else float(max(x,y)/abs(y-x))
            occ[i]+=nu*k*k*dt*fraction
        t+=dt;steps+=1;prev=now;c=cn
        if steps%a.report_every==0 or t>=a.T-1e-12:report()
        if steps>100000:raise RuntimeError('step count exhausted')
    for i,q in enumerate(active):
        if q is not None:
            q.update(t1=t,E1=float(prev[i,0]),c1=c[i],right_censored=True);episodes.append(q)
    for q in episodes:
        q['normalized_D']=q['K']*q['D']/nu**2
        q['normalized_E0']=q['K']*q['E0']/nu**2
        q['normalized_E1']=q['K']*q['E1']/nu**2
        q['energy_defect']=q['E1']-q['E0']-q['input']+q['D']
    summary=dict(status='COMPLETED',n=a.n,kind=a.kind,nu=nu,seed=a.seed,steps=steps,t=t,
        initial_E=e0,final_E=g.ip(v,v)/2,total_D=float(nu*ledger[:,1].sum()),
        global_energy_defect=trace[-1]['global_defect'],max_global_energy_defect=max(abs(r['global_defect']) for r in trace),
        crossings=len(events),episodes=len(episodes),complete_episodes=sum(not q['left_censored'] and not q['right_censored'] for q in episodes),
        shells=trace[-1]['shells'])
    for name,obj in [('summary',summary),('trace',trace),('episodes',episodes),('events',events)]:
        (a.out/(name+'.json')).write_text(json.dumps(obj,indent=2,allow_nan=False))
    print('SUMMARY',json.dumps(summary),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,required=True);p.add_argument('--kind',choices=['heat','random','optimized'],required=True)
    p.add_argument('--nu',type=float,required=True);p.add_argument('--T',type=float,required=True)
    p.add_argument('--dt',type=float,default=.00125);p.add_argument('--cfl',type=float,default=.25)
    p.add_argument('--seed',type=int,default=173);p.add_argument('--alpha',type=float,default=1.)
    p.add_argument('--report-every',type=int,default=10);p.add_argument('--out',type=Path,required=True)
    main(p.parse_args())
