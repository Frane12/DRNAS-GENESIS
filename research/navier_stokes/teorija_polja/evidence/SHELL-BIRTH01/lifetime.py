"""Longer targeted countercontrol; sampled RAW08 memory, not a continuum certificate."""
import argparse, json, math
from pathlib import Path
import numpy as np
from birth import Grid, K, nu, c
def diag(g,u):
    N=g.nonlin(u); E=g.shell(u,u)/2; x=np.arange(len(E))
    U,W,H=[np.clip((x/z**2-1)/3,0,1) for z in (K/2,K,2*K)]
    B=float(U@E);A=float(W@E);C=float(H@E);M=B+c;w=A/(A+c/2);s=C/(A+c/2);P=A/M*s;d=s*(1-w)
    q=1 if P==0 else 1+3*P/d if P<=d else 4+12*(P-d)/w
    G=w*H+d*W-P*U;m=(x-q*K*K)*G
    assert m.min()>-1e-9;m=np.maximum(m,0)
    b=u*(64*g.x.astype(np.int64)**5>=K**4);Nb=g.nonlin(b);Ub=g.shell(b,b);Tb=g.shell(b,Nb);F2=g.shell(Nb,Nb)
    dd=nu*m*Ub/M;jj=G*Tb/M;ss=np.divide(G*G*F2,4*nu*M*m,out=np.zeros_like(G),where=m>0);cost=np.divide(jj*jj,4*dd,out=np.zeros_like(dd),where=dd>0)
    D=float(dd.sum());J=float(jj.sum());S=float(ss.sum());V=float(cost.sum()-J*J/(4*D)) if D else 0.
    assert -1e-8*max(1.,S)<=V<=S+1e-8*max(1.,S)
    raw={}
    for k in (8,16,32):
        Braw=float(E[x>=k*k/4].sum());Fw=float(np.clip((x/k**2-1)/3,0,1)@E);raw[str(k)]=dict(B=Braw,Z=Fw-Braw/16)
    return dict(P=P,D=D,J=J,S=S,V=V,energy=float(E.sum()),raw=raw,energy_work_defect=float(abs(g.shell(u,N).sum())))
def sampled_memory(rows,k):
    bmax=max(r['raw'][str(k)]['B'] for r in rows);tau=1/(nu*k*k);lam=(31/32)/tau
    best=0.;pair=None;count=0
    if bmax>0:
        for i,s in enumerate(rows):
            zs=s['raw'][str(k)]['Z']
            if zs<=0:continue
            for t in rows[i+1:]:
                if t['t']-s['t']>tau+1e-12:break
                zt=t['raw'][str(k)]['Z']
                if zt<=0:break
                count+=1
                val=max(0.,zt-math.exp(-lam*(t['t']-s['t']))*zs)/bmax
                if val>best:best=val;pair=[s['t'],t['t']]
    return dict(K=k,sampled_Bmax=bmax,sampled_positive_windows=count,sampled_memory=best,window=pair,threshold=(.25-1/16)*(1-math.exp(-31/32)),scope='positive sampled knots; sampled Bmax; not a continuum bound')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--n',type=int,required=True);p.add_argument('--dt',type=float,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    g=Grid(a.n);u=g.init();steps=round(.5/a.dt);stride=round(.01/a.dt);assert abs(steps*a.dt-.5)<1e-12 and abs(stride*a.dt-.01)<1e-12
    rows=[]
    for i in range(steps+1):
        if i%stride==0:
            row=diag(g,u);row['t']=i*a.dt;rows.append(row)
            if i%(10*stride)==0:print('BIRTH_STATE',a.n,a.dt,row['t'],row['P'],flush=True)
        if i<steps:u=g.step(u,a.dt)
    hits=[r['t'] for r in rows if r['P']>=.2];active=[r['V']/r['S'] for r in rows if r['t']>0 and .1<r['P']<.2 and r['S']>0]
    out=dict(n=a.n,dt=a.dt,max_P=max(r['P'] for r in rows),first_sampled_point2=min(hits) if hits else None,initial_P=rows[0]['P'],end_P=rows[-1]['P'],active_sampled_fraction_range=[min(active),max(active)] if active else None,raw=[sampled_memory(rows,k) for k in (8,16,32)],max_energy_work_defect=max(r['energy_work_defect'] for r in rows),scope='one T3 adversarial field, sampled diagnostics, not a full .1 to .2 passage or R3 proof',global_R3='OPEN')
    a.out.write_text(json.dumps(dict(summary=out,rows=rows),indent=2,allow_nan=False)+'\n')
    print('BIRTH_CONT_FINAL',json.dumps(out,allow_nan=False),flush=True)
