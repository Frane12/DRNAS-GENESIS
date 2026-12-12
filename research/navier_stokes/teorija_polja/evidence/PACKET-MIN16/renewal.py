"""MIN16: hierarchical complement-work bounds and time renewal budget.
All computations on finite periodic Galerkin solutions; no interval certification."""
import argparse,json,math,sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'PACKET-MIN14'))
from split import setup,diagnostic,moments
from triads import Grid,pad

def bounds(g,v,N,ks,masks,nu,bands):
    u=g.inv(v)
    def B(a,b):
        r=np.zeros_like(u)
        for j in range(3):r+=a[j]*g.inv(1j*g.k[j]*b)
        return g.proj(g.F(r))
    rad=np.sqrt(g.k2)
    blocks=[]
    k=1
    while k<=float(rad[g.mask].max()):
        m=(rad>=k)&(rad<2*k)&g.mask
        if m.any():blocks.append(m)
        k*=2
    n=g.inv(N); BN=B(n,v); L=-nu*g.k2*v
    # derivative of N in the viscous direction, computed via convective form
    DL=-B(g.inv(L),v)-B(u,L)
    out=[]
    for K,m,b in zip(ks,masks,bands):
        uk=v*m;nk=N*m
        W=B(u,uk); Z=-N-W
        w2=np.sum(abs(W)**2,axis=0)*g.w
        z2=np.sum(abs(Z)**2,axis=0)*g.w
        wz=-np.sum(W.conj()*Z,axis=0)*g.w
        S=float(w2.sum()); Z2=float(z2.sum())
        cross=float(wz.real.sum())
        direct=g.ip(nk,nk); D=-g.ip(uk,BN)
        V=g.ip(L*m,nk)+g.ip(uk,DL)
        Hbase=direct-S+D+V-nu*b['Gdot']
        Hdot=Hbase+cross
        upper=[math.sqrt(max(0,S*Z2)),
               sum(math.sqrt(max(0,float(w2[q].sum()*z2[q].sum()))) for q in blocks),
               float(np.sqrt(np.maximum(0,w2*z2)).sum()),
               float(abs(wz).sum()),
               float(np.maximum(0,wz.real).sum())]
        scale=max(1.,S,Z2,abs(Hbase),abs(cross),upper[0])
        assert all(upper[i]+1e-8*scale>=upper[i+1] for i in range(len(upper)-1))
        assert upper[-1]+1e-8*scale>=cross
        assert abs(Hdot-b['netdot'])<2e-8*scale,(Hdot,b['netdot'])
        r=b['R']; beta=cross/S if S>1e-25 else None
        threshold_H=-Hbase/S if S>1e-25 else None
        threshold_R=(1-(direct+D+V-r*nu*b['Gdot'])/S) if S>1e-25 and r is not None else None
        if threshold_R is not None:
            rd=S*(beta-threshold_R)/(nu*b['G'])
            assert abs(rd-b['Rdot'])<2e-8*max(1.,abs(rd),scale/(nu*b['G']))
        names=['global','blocks','mode','polarization','positive_modes']
        out.append(dict(K=K,H=b['net'],Hdot=Hdot,R=r,Rdot=b['Rdot'],S=S,Z2=Z2,cross=cross,
            beta=beta,rho=math.sqrt(max(0,Z2/S)) if S>1e-25 else None,
            cosine=cross/math.sqrt(S*Z2) if S*Z2>1e-50 else None,
            beta_critical_H=threshold_H,beta_critical_R=threshold_R,
            upper_work=dict(zip(names,upper)),
            upper_Hdot=dict(zip(names,[Hbase+x for x in upper])),
            identity_relative=abs(Hdot-b['netdot'])/scale))
    return out

def run(a):
    g,v=setup(a.n,a.kind,a.seed)
    ks=[K for K in (2,4,8,12,16,24,32) if 2*K<=a.n/3]
    rad=np.sqrt(g.k2);masks=[(rad>=K)&(rad<2*K)&g.mask for K in ks]
    nu=a.nu;t=0.;steps=0;N=g.N(v)
    prev,err=diagnostic(g,v,N,nu,ks,masks,True)
    H0=np.array([b['net'] for b in prev]); E0=np.array([b['E'] for b in prev])
    ledger=np.zeros(len(ks)); positive_energy=ledger.copy(); negative_energy=ledger.copy()
    pos_H=ledger.copy(); signed_H=ledger.copy()
    names=['global','blocks','mode','polarization','positive_modes']
    upper_pos=np.zeros((len(ks),len(names)))
    prev_b=bounds(g,v,N,ks,masks,nu,prev)
    counters={name:0 for name in names};counts=0
    events=[];trace=[];anchors=[]; windows=[]
    a.out.mkdir(parents=True,exist_ok=True)
    def audit_count(bb):
        nonlocal counts
        for b in bb:
            if b['S']<=1e-12:continue
            counts+=1
            for name in names:counters[name]+=int(b['upper_Hdot'][name]<0)
    audit_count(prev_b)
    def report(bb,diag):
        row=dict(t=t,steps=steps,E=g.ip(v,v)/2,bands=[])
        for i,b in enumerate(bb):
            row['bands'].append(dict(b,band_energy=diag[i]['E'],
              energy_ledger_defect=float(diag[i]['E']-E0[i]-ledger[i]),
              positive_energy=float(positive_energy[i]),negative_energy=float(negative_energy[i]),
              positive_H_variation=float(pos_H[i]),H_ledger_defect=float(b['H']-H0[i]-signed_H[i]),
              positive_upper_H_variation=dict(zip(names,upper_pos[i].tolist())) if not a.snapshot_only else None))
            if not a.snapshot_only:
                for anchor in anchors:
                    if anchor['i']!=i or anchor['t']>=t:continue
                    bud=upper_pos[i]-anchor['upper']
                    predicted=[names[j] for j,x in enumerate(bud) if anchor['H']+x<0]
                    if predicted:
                        windows.append(dict(K=b['K'],t0=anchor['t'],t1=t,H0=anchor['H'],
                            H1=b['H'],max_sampled_H=anchor['maxH'],bounds=predicted,
                            upper_positive_budget=dict(zip(names,bud.tolist()))))
                if b['H']<0:
                    anchors.append(dict(i=i,t=t,H=b['H'],upper=upper_pos[i].copy(),maxH=b['H']))
        trace.append(row);print(json.dumps(row),flush=True)
        (a.out/'trace.json').write_text(json.dumps(trace,indent=2))
    report(prev_b,prev)
    while t<a.T-1e-12:
        speed=float(np.max(np.sqrt(np.sum(g.inv(v)**2,axis=0))))
        target=min(a.T,(int((t+1e-10)/a.sample)+1)*a.sample)
        dt=min(a.dt,target-t,a.cfl*(2*np.pi/a.n)/max(speed,1e-15),.3/max(nu*float(g.k2[g.mask].max()),1e-15))
        if dt<1e-10:raise RuntimeError('step budget exhausted')
        f1=N-nu*g.k2*v
        v2=v+dt*f1/2; N2=g.N(v2); f2=N2-nu*g.k2*v2
        v3=v+dt*f2/2; N3=g.N(v3); f3=N3-nu*g.k2*v3
        v4=v+dt*f3; N4=g.N(v4); f4=N4-nu*g.k2*v4
        def net(w,M):
            z=moments(g,w,M,masks);return z[:,2]-nu*z[:,1]
        stage=np.stack([net(v,N),net(v2,N2),net(v3,N3),net(v4,N4)])
        weights=np.array([1,2,2,1])[:,None]/6
        ledger+=dt*np.sum(weights*stage,axis=0)
        positive_energy+=dt*np.sum(weights*np.maximum(0,stage),axis=0)
        negative_energy+=dt*np.sum(weights*np.maximum(0,-stage),axis=0)
        old=t; v=g.proj(v+dt*(f1+2*f2+2*f3+f4)/6);t+=dt;steps+=1
        assert np.isfinite(v).all()
        N=g.N(v); at_sample=abs(t-target)<1e-10
        now,err=diagnostic(g,v,N,nu,ks,masks,at_sample)
        d0=np.array([b['netdot'] for b in prev]);d1=np.array([b['netdot'] for b in now])
        signed_H+=dt*(d0+d1)/2
        pos_H+=dt*(np.maximum(0,d0)+np.maximum(0,d1))/2
        if not a.snapshot_only or at_sample:
            now_b=bounds(g,v,N,ks,masks,nu,now)
            audit_count(now_b)
            if not a.snapshot_only:
                U0=np.array([[b['upper_Hdot'][name] for name in names] for b in prev_b])
                U1=np.array([[b['upper_Hdot'][name] for name in names] for b in now_b])
                upper_pos+=dt*(np.maximum(0,U0)+np.maximum(0,U1))/2
                for anchor in anchors:anchor['maxH']=max(anchor['maxH'],now[anchor['i']]['net'])
            prev_b=now_b
        for i,(p,b) in enumerate(zip(prev,now)):
            if p['net']*b['net']<0 and min(p['E'],b['E'])>1e-12:
                e=dict(K=b['K'],direction='up' if b['net']>0 else 'down',t_left=old,t_right=t,
                    H_left=p['net'],H_right=b['net'],energy=b['E'],positive_energy=float(positive_energy[i]))
                events.append(e);print('CROSSING',json.dumps(e),flush=True)
        prev=now
        if at_sample:report(prev_b,now)
        if steps>200000:raise RuntimeError('step budget exhausted')
    if a.pad:
        h=Grid(2*g.n);V=h.proj(pad(v,g,h));NN=h.N(V)
        rr=np.sqrt(h.k2);mm=[(rr>=K)&(rr<2*K)&h.mask for K in ks]
        fine,_=diagnostic(h,V,NN,nu,ks,mm,False)
        fb=bounds(h,V,NN,ks,mm,nu,fine)
        low=(np.max(abs(h.k),axis=0)<g.n/3)&h.mask
        omitted=math.sqrt(max(0,h.ip(NN*(~low),NN*(~low))))/max(math.sqrt(max(0,h.ip(NN,NN))),1e-30)
        pa=dict(t=t,omitted_rhs_fraction=omitted,coarse=prev_b,padded=fb)
        print('PADDED',json.dumps(pa),flush=True)
        (a.out/'padded.json').write_text(json.dumps(pa,indent=2))
    summary=dict(status='COMPLETED',n=a.n,kind=a.kind,t=t,nu=nu,steps=steps,
        snapshot_only=a.snapshot_only,diagnostic_points=counts,negative_upper_counts=counters,
        crossings=len(events),no_renewal_windows=len(windows),
        no_renewal_sampled_violations=sum(w['max_sampled_H']>0 for w in windows),
        max_identity_relative=max(b['identity_relative'] for r in trace for b in r['bands']),
        max_energy_ledger=max(abs(b['energy_ledger_defect']) for r in trace for b in r['bands']),
        max_H_ledger=max(abs(b['H_ledger_defect']) for r in trace for b in r['bands']))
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
