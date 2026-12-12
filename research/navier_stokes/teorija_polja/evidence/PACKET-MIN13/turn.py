"""MIN13: exact directional derivative of signed shell work and threshold crossing."""
import argparse,json,math,sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'PACKET-MIN12'))
from memory import setup
from triads import cross

def moments(g,v,N,masks):
    u2=np.sum(abs(v)**2,axis=0)*g.w
    j=np.sum((v.conj()*N).real,axis=0)*g.w
    return np.array([[u2[m].sum()/2,(u2[m]*g.k2[m]).sum(),j[m].sum()] for m in masks])

def diagnostic(g,v,N,nu,ks,masks,check=False):
    L=-nu*g.k2*v; H=N+L
    u=g.inv(v); w=g.inv(g.curl(v))
    def DN(h):
        return g.proj(g.F(cross(g.inv(h),w)+cross(u,g.inv(g.curl(h)))))
    dnN=DN(N); dnL=DN(L)
    def inner(a,b):
        x=np.sum((a.conj()*b).real,axis=0)*g.w
        return np.array([x[m].sum() for m in masks])
    E,G,J=moments(g,v,N,masks).T
    j_direct_N=inner(N,N)
    j_direct_L=inner(L,N)
    j_renew_N=inner(v,dnN)
    j_renew_L=inner(v,dnL)
    Jdot=j_direct_N+j_direct_L+j_renew_N+j_renew_L
    g_N=2*inner(g.k2*v,N);g_L=2*inner(g.k2*v,L);Gdot=g_N+g_L
    fd_error=None
    if check:
        eps=1e-5*math.sqrt(g.ip(v,v))/max(math.sqrt(g.ip(H,H)),1e-15)
        eps=min(eps,1e-4)
        vp=v+eps*H;vm=v-eps*H
        fd=(moments(g,vp,g.N(vp),masks)-moments(g,vm,g.N(vm),masks))/(2*eps)
        fd_error=float(np.max(abs(fd[:,2]-Jdot)/np.maximum(1.,abs(Jdot))))
        gd_error=float(np.max(abs(fd[:,1]-Gdot)/np.maximum(1.,abs(Gdot))))
        assert fd_error<2e-5,(fd_error,eps)
        assert gd_error<2e-5,(gd_error,eps)
    rows=[]
    for i,K in enumerate(ks):
        den=nu*G[i]; R=J[i]/den if den>1e-18 else None
        terms=None; rd=None
        if R is not None:
            terms=dict(direct_nonlinear=float(j_direct_N[i]/den),direct_viscous=float(j_direct_L[i]/den),
                nonlinear_renewal=float(j_renew_N[i]/den),viscous_renewal=float(j_renew_L[i]/den),
                denominator_nonlinear=float(-R*nu*g_N[i]/den),denominator_viscous=float(-R*nu*g_L[i]/den))
            rd=float((Jdot[i]-R*nu*Gdot[i])/den)
            assert abs(sum(terms.values())-rd)<1e-8*max(1.,sum(abs(x) for x in terms.values()))
        rows.append(dict(K=K,E=float(E[i]),G=float(G[i]),J=float(J[i]),net=float(J[i]-den),
            Jdot=float(Jdot[i]),Gdot=float(Gdot[i]),netdot=float(Jdot[i]-nu*Gdot[i]),
            R=None if R is None else float(R),Rdot=rd,terms=terms))
    return rows,fd_error

def run(a):
    g,v=setup(a.n,a.kind,a.seed)
    ks=[K for K in (2,4,8,12,16,24,32) if 2*K<=a.n/3]
    rad=np.sqrt(g.k2); masks=[(rad>=K)&(rad<2*K)&g.mask for K in ks]
    nu=a.nu;t=0.;steps=0;N=g.N(v)
    prev,err=diagnostic(g,v,N,nu,ks,masks,True)
    e0=np.array([b['E'] for b in prev]);ledger=np.zeros(len(ks))
    a.out.mkdir(parents=True,exist_ok=True)
    trace=[];crossings=[];max_error=err or 0.
    def report(bands,err):
        row=dict(t=t,steps=steps,E=g.ip(v,v)/2,fd_error=err,bands=[dict(b,energy_ledger_defect=float(b['E']-e0[i]-ledger[i])) for i,b in enumerate(bands)])
        trace.append(row);print(json.dumps(row),flush=True)
        (a.out/'trace.json').write_text(json.dumps(trace,indent=2))
    report(prev,err)
    while t<a.T-1e-12:
        speed=float(np.max(np.sqrt(np.sum(g.inv(v)**2,axis=0))))
        target=min(a.T,(int((t+1e-10)/a.sample)+1)*a.sample)
        dt=min(a.dt,target-t,.25*(2*np.pi/a.n)/max(speed,1e-15),.3/max(nu*float(g.k2[g.mask].max()),1e-15))
        if dt<1e-10:raise RuntimeError('step budget exhausted')
        f1=N-nu*g.k2*v
        v2=v+dt*f1/2; N2=g.N(v2); f2=N2-nu*g.k2*v2
        v3=v+dt*f2/2; N3=g.N(v3); f3=N3-nu*g.k2*v3
        v4=v+dt*f3; N4=g.N(v4); f4=N4-nu*g.k2*v4
        def net(w,M):
            z=moments(g,w,M,masks);return z[:,2]-nu*z[:,1]
        ledger+=dt*(net(v,N)+2*net(v2,N2)+2*net(v3,N3)+net(v4,N4))/6
        v=g.proj(v+dt*(f1+2*f2+2*f3+f4)/6); old_t=t;t+=dt;steps+=1
        assert np.isfinite(v).all()
        N=g.N(v); at_sample=abs(t-target)<1e-10
        now,err=diagnostic(g,v,N,nu,ks,masks,at_sample)
        if err is not None:max_error=max(max_error,err)
        for p,b in zip(prev,now):
            if p['R'] is None or b['R'] is None:continue
            if (p['R']-1)*(b['R']-1)<0 and min(p['E'],b['E'])>1e-12:
                row=dict(K=b['K'],direction='down' if b['R']<1 else 'up',t_left=old_t,t_right=t,
                    left=p,right=b)
                crossings.append(row);print('CROSSING',json.dumps(row),flush=True)
        prev=now
        if at_sample:report(now,err)
        if steps>200000:raise RuntimeError('step budget exhausted')
    (a.out/'crossings.json').write_text(json.dumps(crossings,indent=2))
    summary=dict(status='COMPLETED',n=a.n,kind=a.kind,t=t,steps=steps,nu=nu,
        max_fd_error=max_error,max_ledger_defect=max(abs(b['energy_ledger_defect']) for r in trace for b in r['bands']),
        crossing_counts={str(K):{d:sum(c['K']==K and c['direction']==d for c in crossings) for d in ('up','down')} for K in ks})
    print('SUMMARY',json.dumps(summary),flush=True)
    (a.out/'summary.json').write_text(json.dumps(summary,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,required=True);p.add_argument('--kind',choices=['heat','random','optimized'],required=True)
    p.add_argument('--nu',type=float,required=True);p.add_argument('--T',type=float,required=True)
    p.add_argument('--dt',type=float,default=.00125);p.add_argument('--sample',type=float,default=.02)
    p.add_argument('--seed',type=int,default=173);p.add_argument('--out',type=Path,required=True)
    run(p.parse_args())
