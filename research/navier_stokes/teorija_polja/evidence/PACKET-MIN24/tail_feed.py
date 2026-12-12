"""MIN24: exact tail-energy feeding split and conditional scalar comparison."""
import argparse,json,math,sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'PACKET-MIN14'))
from split import setup,moments

def main(a):
    g,v=setup(a.n,a.kind,a.seed)
    rad=np.sqrt(g.k2)
    ks=[k for k in (2,4,8,16,32) if k<=a.n/3]
    masks=[(rad>=k)&g.mask for k in ks]
    nu=a.nu;t=0.;steps=0;N=g.N(v)
    initial=g.ip(v,v)/2
    ledger=0.;trace=[];events=[];anchors=[];finished=[]
    max_split=0.;max_bound=0.;max_energy=0.
    a.out.mkdir(parents=True,exist_ok=True)
    def norm(x):return math.sqrt(max(0.,g.ip(x,x)))
    def diag(v,N):
        nonlocal max_split,max_bound
        rows=[]
        for k,m in zip(ks,masks):
            l=v*(~m);h=v*m;ll=g.inv(l);hh=g.inv(h)
            grad=np.stack([g.inv(1j*g.k[j]*l) for j in range(3)],axis=0)
            # grad[j,i] = partial_j l_i, symmetric strain in physical space.
            sym=(grad+np.swapaxes(grad,0,1))/2
            s=float(np.max(np.sqrt(np.sum(sym*sym,axis=(0,1)))))
            adv=np.sum(ll[:,None,...]*grad,axis=0)
            forcing=-g.proj(g.F(adv))*m
            f=norm(forcing);r=norm(h)
            jll=g.ip(h,forcing)
            jhl=-g.ip(h,g.proj(g.F(np.sum(hh[:,None,...]*grad,axis=0))))
            j=g.ip(h,N);G=g.ip(h,g.k2*h);H=j-nu*G
            rate=s-nu*k*k
            upper=r*f+rate*r*r
            scale=max(1.,abs(j),abs(jll)+abs(jhl))
            split=abs(j-jll-jhl)/scale
            excess=max(0.,H-upper)/max(1.,abs(H),abs(upper))
            assert split<2e-8,(k,split)
            assert excess<2e-8,(k,excess)
            max_split=max(max_split,split);max_bound=max(max_bound,excess)
            rows.append(dict(K=k,r=r,E=r*r/2,J=j,H=H,low_low=jll,high_low=jhl,
                low_forcing=f,strain_bound=s,rate=rate,upper=upper,D_rate=nu*G,
                forcing_alignment=jll/(r*f) if r*f>1e-14 else None,
                strain_alignment=jhl/(s*r*r) if s*r*r>1e-14 else None))
        return rows
    def report(rows):
        nonlocal max_energy
        E=g.ip(v,v)/2;defect=E-initial+ledger
        max_energy=max(max_energy,abs(defect))
        row=dict(t=t,steps=steps,E=E,global_defect=defect,tails=rows)
        trace.append(row);print(json.dumps(row),flush=True)
        for i,b in enumerate(rows):
            anchors.append(dict(i=i,K=b['K'],t0=t,r0=b['r'],bound=b['r'],max_excess=0.,max_relative_excess=0.,negative_windows=0))
    prev=diag(v,N);report(prev)
    while t<a.T-1e-12:
        u=g.inv(v);vmax=float(np.max(np.sqrt(np.sum(u*u,axis=0))))
        dt=min(a.dt,a.T-t,a.cfl*(2*np.pi/a.n)/max(vmax,1e-15),.3/max(nu*float(g.k2[g.mask].max()),1e-15))
        if dt<1e-10:raise RuntimeError('step budget exhausted')
        f1=N-nu*g.k2*v
        v2=v+dt*f1/2;N2=g.N(v2);f2=N2-nu*g.k2*v2
        v3=v+dt*f2/2;N3=g.N(v3);f3=N3-nu*g.k2*v3
        v4=v+dt*f3;N4=g.N(v4);f4=N4-nu*g.k2*v4
        def D(w):return nu*g.ip(w,g.k2*w)
        ledger+=dt*(D(v)+2*D(v2)+2*D(v3)+D(v4))/6
        v=g.proj(v+dt*(f1+2*f2+2*f3+f4)/6);N=g.N(v)
        assert np.isfinite(v).all()
        now=diag(v,N)
        for i,(p,b) in enumerate(zip(prev,now)):
            if p['H']*b['H']<0 and min(p['E'],b['E'])>1e-12:
                events.append(dict(K=b['K'],t_left=t,t_right=t+dt,direction='up' if b['H']>0 else 'down',left=p,right=b))
        for q in anchors:
            i=q['i'];p=prev[i];b=now[i]
            # Endpoint maxima are NOT certified interval suprema.
            rate=max(p['rate'],b['rate']);feed=max(p['low_forcing'],b['low_forcing'])
            x=dt*rate
            fac=math.expm1(x)/rate if abs(x)>1e-10 else dt*(1+x/2)
            q['bound']=math.exp(x)*q['bound']+feed*fac
            excess=max(0.,b['r']-q['bound'])
            q['max_excess']=max(q['max_excess'],excess)
            q['max_relative_excess']=max(q['max_relative_excess'],excess/max(1e-12,b['r']))
            q['negative_windows']+=int(max(p['upper'],b['upper'])<0.)
        t+=dt;steps+=1;prev=now
        if steps%a.report_every==0 or t>=a.T-1e-12:report(now)
        if steps>100000:raise RuntimeError('step count exhausted')
    for q in anchors:
        b=prev[q['i']];q.update(t1=t,r1=b['r'])
        if q['t0']<t:finished.append(q)
    summary=dict(status='COMPLETED',n=a.n,kind=a.kind,nu=nu,seed=a.seed,steps=steps,t=t,
        initial_E=initial,final_E=g.ip(v,v)/2,total_D=ledger,max_energy_defect=max_energy,
        max_split_relative=max_split,max_pointwise_bound_excess=max_bound,
        sampled_comparison_windows=len(finished),sampled_comparison_excesses=sum(q['max_excess']>1e-9 for q in finished),
        max_sampled_comparison_excess=max([q['max_excess'] for q in finished]+[0.]),
        crossings=len(events),tails=prev)
    for name,obj in [('summary',summary),('trace',trace),('events',events),('windows',finished)]:
        (a.out/(name+'.json')).write_text(json.dumps(obj,indent=2,allow_nan=False))
    print('SUMMARY',json.dumps(summary),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,required=True);p.add_argument('--kind',choices=['heat','random','optimized'],required=True)
    p.add_argument('--nu',type=float,required=True);p.add_argument('--T',type=float,required=True)
    p.add_argument('--dt',type=float,default=.00125);p.add_argument('--cfl',type=float,default=.25)
    p.add_argument('--seed',type=int,default=173);p.add_argument('--report-every',type=int,default=10)
    p.add_argument('--out',type=Path,required=True)
    main(p.parse_args())
