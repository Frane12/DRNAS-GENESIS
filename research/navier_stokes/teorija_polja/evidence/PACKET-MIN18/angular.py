"""MIN18: relative angular speed, common skew transport cancellation, and finite-window renewal budgets."""
import argparse,json,math,sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'PACKET-MIN14'))
from split import setup,moments,diagnostic
from triads import Grid,pad

def angular(g,v,N,nu,ks,masks,check=False):
    u=g.inv(v);L=-nu*g.k2*v;h=N+L
    n=g.inv(N); l=g.inv(L); hp=n+l
    def B(a,b):
        r=np.zeros_like(u)
        for j in range(3):r+=a[j]*g.inv(1j*g.k[j]*b)
        return g.proj(g.F(r))
    BN=B(n,v);BL=B(l,v);BuN=B(u,N);BuL=B(u,L)
    ndot=-BN-BL-BuN-BuL
    N2=g.ip(N,N); out=[]
    for K,m in zip(ks,masks):
        uk=v*m;nk=N*m;lk=L*m;hk=h*m
        W=B(u,uk); Z=-N-W
        S=g.ip(W,W);U=g.ip(Z,Z)
        J=g.ip(uk,nk);G=g.ip(uk,g.k2*uk);H=J-nu*G
        direct=g.ip(nk,nk);D=-g.ip(uk,BN)
        V=g.ip(lk,nk)-g.ip(uk,BL+BuL)
        Gdot=2*g.ip(g.k2*uk,hk)
        Hbase=direct-S+D+V-nu*Gdot
        A=-g.ip(Z,W);Hdot=Hbase+A
        independent=g.ip(hk,nk)+g.ip(uk,ndot*m)-nu*Gdot
        defect=abs(Hdot-independent)/max(1.,abs(Hbase),abs(A),abs(independent))
        assert defect<2e-8,(K,defect)
        row=dict(K=K,H=H,Hdot=Hdot,Hbase=Hbase,S=S,U=U,
                 available_work=math.sqrt(max(0,S*U)),cross=A,identity_relative=defect,
                 E=g.ip(uk,uk)/2,R=J/(nu*G) if nu*G>1e-18 else None)
        if min(S,U)<=1e-22*max(1.,N2):
            row.update(c=None,theta=None,speed=None)
            out.append(row);continue
        nw=math.sqrt(S);nz=math.sqrt(U)
        a=W/nw;b=-Z/nz
        wd=B(hp,uk)+B(u,hk);zd=-ndot-wd
        ad=(wd-a*g.ip(a,wd))/nw
        bd=(-zd+b*g.ip(b,zd))/nz
        c=max(-1.,min(1.,g.ip(a,b)));cd=g.ip(ad,b)+g.ip(a,bd)
        aa=B(u,W)/nw
        bb=(BuN+B(u,W))/nz # B_u(-Z)/||Z||; Z=-N-W
        skewdef=max(abs(g.ip(a,aa)),abs(g.ip(b,bb)),abs(g.ip(aa,b)+g.ip(a,bb)))
        scale=max(1.,math.sqrt(g.ip(aa,aa)),math.sqrt(g.ip(bb,bb)))
        assert skewdef<2e-8*scale,(K,skewdef)
        # remove any common skew transport. Least-squares lambda is optional.
        den=g.ip(aa,aa)+g.ip(bb,bb)
        lam=-(g.ip(ad,aa)+g.ip(bd,bb))/den if den>1e-22 else 0.
        def norm(x):return math.sqrt(max(0,g.ip(x,x)))
        speeds=[];errors=[]
        for x in (0.,1.,lam):
            ar=ad+x*aa;br=bd+x*bb
            speeds.append(norm(ar)+norm(br))
            errors.append(abs(g.ip(ar,b)+g.ip(a,br)-cd))
        speed=min(speeds);sine=math.sqrt(max(0,1-c*c))
        assert abs(cd)<=sine*speed+2e-7*max(1.,speed)
        assert max(errors)<2e-8*max(1.,abs(cd),*speeds)
        row.update(c=c,theta=math.acos(c),cdot=cd,theta_dot=-cd/sine if sine>1e-10 else None,
            beta=A/S,rho=nz/nw,c_critical=-Hbase/(nw*nz),speed=speed,
            speed_raw=speeds[0],speed_transport=speeds[1],speed_optimized=speeds[2],
            lambda_opt=lam,skew_relative=skewdef/scale,
            actual_angular_ratio=abs(cd)/(sine*speed) if sine*speed>1e-15 else None)
        if check and not any(q.get('fd_error') is not None for q in out):
            eps=min(1e-5,1e-5*nw/max(norm(wd),1e-30),1e-5*nz/max(norm(zd),1e-30),
                    1e-5*norm(v)/max(norm(h),1e-30))
            def evaluate(q):
                w=B(g.inv(q),q*m);z=-g.N(q)-w
                return -g.ip(w,z)/(norm(w)*norm(z))
            fd=(evaluate(v+eps*h)-evaluate(v-eps*h))/(2*eps)
            er=abs(fd-cd)/max(1.,abs(fd),abs(cd))
            assert er<2e-4,(K,er)
            row.update(fd_error=er,fd_cdot=fd)
        out.append(row)
    if check:
        ref,_=diagnostic(g,v,N,nu,ks,masks,False)
        for q,r in zip(out,ref):
            assert abs(q['Hdot']-r['netdot'])<2e-8*max(1.,abs(q['Hdot']),abs(q['Hbase']),abs(q['cross']))
    return out

def run(a):
    g,v=setup(a.n,a.kind,a.seed)
    ks=[K for K in (2,4,8,12,16,24,32) if 2*K<=a.n/3]
    rad=np.sqrt(g.k2);masks=[(rad>=K)&(rad<2*K)&g.mask for K in ks]
    nu=a.nu;t=0.;steps=0;N=g.N(v)
    prev=angular(g,v,N,nu,ks,masks,True)
    anchors=[];windows=[];trace=[];events=[]
    e0=np.array([b['E'] for b in prev]);ledger=np.zeros(len(ks))
    a.out.mkdir(parents=True,exist_ok=True)
    stats=dict(points=0,negative_c_critical_above_one=0,instant_Hdot_bound_negative=0,
        angle_windows=0,angle_window_violations=0,nonrenewal_windows=0,
        nonrenewal_window_violations=0)
    def report(bb):
        row=dict(t=t,steps=steps,E=g.ip(v,v)/2,bands=[dict(b,energy_ledger_defect=float(b['E']-e0[i]-ledger[i])) for i,b in enumerate(bb)])
        trace.append(row);print(json.dumps(row),flush=True)
        for i,b in enumerate(bb):
            if a.snapshot_only or b['theta'] is None:continue
            # All anchors are prior states only. The future coefficient path is observed,
            # not predicted; budgets are quadrature diagnostics rather than certified enclosures.
            for q in anchors:
                if q['i']!=i or not q['valid'] or q['t']>=t:continue
                if q['theta0']-q['budget']>0:
                    stats['angle_windows']+=1
                    stats['angle_window_violations']+=int(q['max_c_excess']>1e-5)
                if q['H0']<0 and q['H0']+q['Hbudget']<0:
                    stats['nonrenewal_windows']+=1
                    stats['nonrenewal_window_violations']+=int(q['max_H']>1e-10)
                    windows.append(dict(K=b['K'],t0=q['t'],t1=t,H0=q['H0'],H1=b['H'],
                        Hbudget=q['Hbudget'],max_H=q['max_H'],angle_budget=q['budget'],
                        max_c_excess=q['max_c_excess']))
            anchors.append(dict(i=i,t=t,theta0=b['theta'],H0=b['H'],budget=0.,Hbudget=0.,
                                max_H=b['H'],max_c_excess=0.,valid=True))
        (a.out/'trace.json').write_text(json.dumps(trace,indent=2))
    def count(bb):
        for b in bb:
            if b['theta'] is None:continue
            stats['points']+=1
            stats['negative_c_critical_above_one']+=int(b['c_critical']>1.)
            stats['instant_Hdot_bound_negative']+=int(b['Hbase']+b['available_work']<0)
    count(prev);report(prev)
    while t<a.T-1e-12:
        speed=float(np.max(np.sqrt(np.sum(g.inv(v)**2,axis=0))))
        target=min(a.T,(int((t+1e-10)/a.sample)+1)*a.sample)
        dt=min(a.dt,target-t,a.cfl*(2*np.pi/a.n)/max(speed,1e-15),.3/max(nu*float(g.k2[g.mask].max()),1e-15))
        if dt<1e-10:raise RuntimeError('step budget exhausted')
        f1=N-nu*g.k2*v
        v2=v+dt*f1/2;N2=g.N(v2);f2=N2-nu*g.k2*v2
        v3=v+dt*f2/2;N3=g.N(v3);f3=N3-nu*g.k2*v3
        v4=v+dt*f3;N4=g.N(v4);f4=N4-nu*g.k2*v4
        def net(w,M):
            z=moments(g,w,M,masks);return z[:,2]-nu*z[:,1]
        ledger+=dt*(net(v,N)+2*net(v2,N2)+2*net(v3,N3)+net(v4,N4))/6
        old=t;v=g.proj(v+dt*(f1+2*f2+2*f3+f4)/6);t+=dt;steps+=1
        assert np.isfinite(v).all()
        N=g.N(v); at_sample=abs(t-target)<1e-10
        if not a.snapshot_only or at_sample:
            now=angular(g,v,N,nu,ks,masks,at_sample);count(now)
            if not a.snapshot_only:
                for q in anchors:
                    i=q['i'];p=prev[i];b=now[i]
                    if not q['valid'] or p['theta'] is None or b['theta'] is None:
                        q['valid']=False;continue
                    c0=math.cos(max(0,q['theta0']-q['budget']))
                    q['budget']+=dt*(p['speed']+b['speed'])/2
                    c1=math.cos(max(0,q['theta0']-q['budget']))
                    h0=p['Hbase']+p['available_work']*c0
                    h1=b['Hbase']+b['available_work']*c1
                    q['Hbudget']+=dt*(max(0,h0)+max(0,h1))/2
                    q['max_H']=max(q['max_H'],b['H'])
                    q['max_c_excess']=max(q['max_c_excess'],b['c']-c1)
                for p,b in zip(prev,now):
                    if p['H']*b['H']<0 and min(p['E'],b['E'])>1e-12:
                        ev=dict(K=b['K'],direction='up' if b['H']>0 else 'down',
                                t_left=old,t_right=t,left=p,right=b)
                        events.append(ev);print('CROSSING',json.dumps(ev),flush=True)
            prev=now
            if at_sample:report(now)
        if steps>200000:raise RuntimeError('step budget exhausted')
    if a.pad:
        h=Grid(2*g.n);V=h.proj(pad(v,g,h));NN=h.N(V)
        rr=np.sqrt(h.k2);mm=[(rr>=K)&(rr<2*K)&h.mask for K in ks]
        fine=angular(h,V,NN,nu,ks,mm,True)
        low=(np.max(abs(h.k),axis=0)<g.n/3)&h.mask
        omitted=math.sqrt(max(0,h.ip(NN*(~low),NN*(~low))))/max(math.sqrt(max(0,h.ip(NN,NN))),1e-30)
        pa=dict(t=t,omitted_rhs_fraction=omitted,coarse=prev,padded=fine)
        print('PADDED',json.dumps(pa),flush=True)
        (a.out/'padded.json').write_text(json.dumps(pa,indent=2))
    valid=[b for r in trace for b in r['bands'] if b['theta'] is not None]
    summary=dict(status='COMPLETED',n=a.n,kind=a.kind,t=t,nu=nu,steps=steps,
        snapshot_only=a.snapshot_only,**stats,crossings=len(events),
        max_identity_relative=max(b['identity_relative'] for r in trace for b in r['bands']),
        max_fd_error=max([b.get('fd_error',0.) for b in valid]+[0.]),
        max_skew_relative=max([b['skew_relative'] for b in valid]+[0.]),
        max_energy_ledger=max(abs(b['energy_ledger_defect']) for r in trace for b in r['bands']),
        min_speed_ratio=min([b['speed']/b['speed_raw'] for b in valid if b['speed_raw']>1e-15]+[1.]))
    print('SUMMARY',json.dumps(summary),flush=True)
    for name,obj in [('crossings',events),('windows',windows),('summary',summary)]:
        (a.out/(name+'.json')).write_text(json.dumps(obj,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,required=True);p.add_argument('--kind',choices=['heat','random','optimized'],required=True)
    p.add_argument('--nu',type=float,required=True);p.add_argument('--T',type=float,required=True)
    p.add_argument('--dt',type=float,default=.00125);p.add_argument('--sample',type=float,default=.02)
    p.add_argument('--cfl',type=float,default=.25);p.add_argument('--seed',type=int,default=173)
    p.add_argument('--snapshot-only',action='store_true');p.add_argument('--pad',action='store_true');p.add_argument('--out',type=Path,required=True)
    run(p.parse_args())
