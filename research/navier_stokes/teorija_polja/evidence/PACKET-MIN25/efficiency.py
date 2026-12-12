"""MIN25: signed geometric efficiency rates of the two exact tail-feed channels."""
import argparse,json,math,sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'PACKET-MIN14'))
from split import setup

def main(a):
    g,v=setup(a.n,a.kind,a.seed)
    rad=np.sqrt(g.k2)
    ks=[k for k in (2,4,8,16,32) if k<=a.n/3]
    masks=[(rad>=k)&g.mask for k in ks]
    nu=a.nu;t=0.;steps=0;N=g.N(v);initial=g.ip(v,v)/2
    trace=[];events=[];ledger=0.
    stats=dict(points=0,nondegenerate=0,geometry_negative=0,amplitude_positive_geometry_brake=0,
        negative_H_positive_geometry=0,positive_H_negative_geometry=0,
        upward_crossings=0,downward_crossings=0,max_transfer_defect=0.,max_rate_defect=0.,
        max_normalized_split_defect=0.,max_angle_bound_excess=0.,max_fd_error=0.,max_energy_defect=0.)
    a.out.mkdir(parents=True,exist_ok=True)
    def norm(x):return math.sqrt(max(0.,g.ip(x,x)))
    def grad(x):return np.stack([g.inv(1j*g.k[j]*x) for j in range(3)],axis=0)
    def B(u,dx):return -g.proj(g.F(np.sum(u[:,None,...]*dx,axis=0)))
    def relative(x,y):
        return abs(x-y)/max(1.,abs(x),abs(y))
    def channel(h,hd,r,rd,F,Fd):
        f=norm(F);j=g.ip(h,F);jd=g.ip(hd,F)+g.ip(h,Fd)
        q=dict(norm=f,work=j,work_rate=jd,c=None,cdot=None,amplitude_rate=None,geometry_rate=None,angle_bound=None,relative_angle_speed=None)
        if min(r,f)<=1e-12:return q
        fd=g.ip(F,Fd)/f
        x=h/r;y=F/f;xd=(hd-x*rd)/r;yd=(Fd-y*fd)/f
        c=float(np.clip(g.ip(x,y),-1.,1.))
        cd=g.ip(xd,y)+g.ip(x,yd)
        amp=(rd*f+r*fd)*c;geo=r*f*cd
        defect=relative(jd,amp+geo)
        stats['max_normalized_split_defect']=max(stats['max_normalized_split_defect'],defect)
        assert defect<2e-8,(defect,jd,amp,geo)
        speed=norm(xd)+norm(yd)
        if 1+c>1e-6:
            pt=yd-g.ip(yd,x)/(1+c)*(x+y)
            speed=min(speed,norm(xd-pt))
        bound=math.sqrt(max(0.,1-c*c))*speed
        excess=max(0.,abs(cd)-bound)/max(1.,abs(cd),bound)
        stats['max_angle_bound_excess']=max(stats['max_angle_bound_excess'],excess)
        assert excess<2e-7,(c,cd,bound,excess)
        q.update(c=c,cdot=cd,amplitude_rate=amp,geometry_rate=geo,
                 angle_bound=bound,relative_angle_speed=speed)
        return q
    def diag(v,N,check=False):
        Vdot=N-nu*g.k2*v;u=g.inv(v);ud=g.inv(Vdot)
        Nd=B(ud,grad(v))+B(u,grad(Vdot));out=[]
        for k,m in zip(ks,masks):
            l=v*(~m);h=v*m;ld=Vdot*(~m);hd=Vdot*m
            ll=g.inv(l);hh=g.inv(h);lld=g.inv(ld);hhd=g.inv(hd)
            dl=grad(l);dld=grad(ld)
            F=B(ll,dl)*m;Q=B(hh,dl)*m
            Fd=(B(lld,dl)+B(ll,dld))*m
            Qd=(B(hhd,dl)+B(hh,dld))*m
            r=norm(h);rd=g.ip(h,hd)/r if r>1e-12 else 0.
            p=channel(h,hd,r,rd,F,Fd);q=channel(h,hd,r,rd,Q,Qd)
            J=g.ip(h,N);D=nu*g.ip(h,g.k2*h);H=J-D
            Dd=2*nu*g.ip(hd,g.k2*h)
            Hd=p['work_rate']+q['work_rate']-Dd
            direct=g.ip(hd,N)+g.ip(h,Nd)-Dd
            err=relative(J,p['work']+q['work']);errd=relative(Hd,direct)
            assert err<2e-8,(k,err)
            assert errd<2e-8,(k,errd)
            stats['max_transfer_defect']=max(stats['max_transfer_defect'],err)
            stats['max_rate_defect']=max(stats['max_rate_defect'],errd)
            stats['points']+=1
            A=G=None;eta=crit=None
            C=r*(p['norm']+q['norm'])
            if C>1e-14:
                eta=J/C;crit=D/C
            if p['geometry_rate'] is not None and q['geometry_rate'] is not None:
                A=p['amplitude_rate']+q['amplitude_rate']-Dd
                G=p['geometry_rate']+q['geometry_rate']
                stats['nondegenerate']+=1
                stats['geometry_negative']+=int(G<0)
                stats['amplitude_positive_geometry_brake']+=int(A>0 and A+G<0)
                stats['negative_H_positive_geometry']+=int(H<0 and G>0)
                stats['positive_H_negative_geometry']+=int(H>0 and G<0)
            out.append(dict(K=k,E=r*r/2,H=H,Hdot=Hd,J=J,D=D,Ddot=Dd,capacity=C,eta=eta,
                eta_critical=crit,amplitude_viscous_rate=A,geometry_rate=G,low_low=p,high_low=q))
        if check:
            eps=min(1e-5,1e-5*max(norm(v),1e-15)/max(norm(Vdot),1e-15))
            vp=v+eps*Vdot;vm=v-eps*Vdot;np_=g.N(vp);nm_=g.N(vm)
            for m,row in zip(masks,out):
                def energy_rate(w,n):
                    h=w*m
                    return g.ip(h,n)-nu*g.ip(h,g.k2*h)
                fd=(energy_rate(vp,np_)-energy_rate(vm,nm_))/(2*eps)
                err=relative(fd,row['Hdot'])
                assert err<2e-4,(row['K'],err)
                stats['max_fd_error']=max(stats['max_fd_error'],err)
        return out
    def report(rows):
        E=g.ip(v,v)/2;defect=E-initial+ledger
        stats['max_energy_defect']=max(stats['max_energy_defect'],abs(defect))
        row=dict(t=t,steps=steps,E=E,global_defect=defect,tails=rows)
        trace.append(row);print(json.dumps(row),flush=True)
    prev=diag(v,N,True);prev_t=t;report(prev)
    while t<a.T-1e-12:
        u=g.inv(v);vmax=float(np.max(np.sqrt(np.sum(u*u,axis=0))))
        dt=min(a.dt,a.T-t,a.cfl*(2*np.pi/a.n)/max(vmax,1e-15),.3/max(nu*float(g.k2[g.mask].max()),1e-15))
        if dt<1e-10:raise RuntimeError('step budget exhausted')
        f1=N-nu*g.k2*v;v2=v+dt*f1/2;N2=g.N(v2);f2=N2-nu*g.k2*v2
        v3=v+dt*f2/2;N3=g.N(v3);f3=N3-nu*g.k2*v3
        v4=v+dt*f3;N4=g.N(v4);f4=N4-nu*g.k2*v4
        def D(w):return nu*g.ip(w,g.k2*w)
        ledger+=dt*(D(v)+2*D(v2)+2*D(v3)+D(v4))/6
        v=g.proj(v+dt*(f1+2*f2+2*f3+f4)/6);N=g.N(v)
        assert np.isfinite(v).all()
        t+=dt;steps+=1
        sample=steps%a.report_every==0 or t>=a.T-1e-12
        if sample or not a.snapshot_only:
            now=diag(v,N,sample)
            for p,b in zip(prev,now):
                if p['H']*b['H']<0 and min(p['E'],b['E'])>1e-12:
                    direction='up' if b['H']>0 else 'down'
                    stats['upward_crossings' if direction=='up' else 'downward_crossings']+=1
                    events.append(dict(K=b['K'],direction=direction,t_left=prev_t,t_right=t,left=p,right=b))
            prev=now;prev_t=t
            if sample:report(now)
        if steps>100000:raise RuntimeError('step count exhausted')
    summary=dict(status='COMPLETED',n=a.n,kind=a.kind,nu=nu,seed=a.seed,steps=steps,t=t,
        snapshot_only=a.snapshot_only,initial_E=initial,final_E=g.ip(v,v)/2,total_D=ledger,
        **stats,tails=prev)
    for name,obj in [('summary',summary),('trace',trace),('events',events)]:
        (a.out/(name+'.json')).write_text(json.dumps(obj,indent=2,allow_nan=False))
    print('SUMMARY',json.dumps(summary),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,required=True);p.add_argument('--kind',choices=['heat','random','optimized'],required=True)
    p.add_argument('--nu',type=float,required=True);p.add_argument('--T',type=float,required=True)
    p.add_argument('--dt',type=float,default=.00125);p.add_argument('--cfl',type=float,default=.25)
    p.add_argument('--seed',type=int,default=173);p.add_argument('--report-every',type=int,default=10)
    p.add_argument('--snapshot-only',action='store_true');p.add_argument('--out',type=Path,required=True)
    main(p.parse_args())
