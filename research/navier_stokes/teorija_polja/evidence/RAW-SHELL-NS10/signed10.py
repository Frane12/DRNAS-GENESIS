"""NS10: signed radial coherence on original NS09 checkpoint fields, no evolution."""
import argparse,hashlib,io,json,sys,zipfile
from pathlib import Path
from fractions import Fraction as F
from random import Random
import numpy as np
base=Path(__file__).resolve().parents[1]
for name in ('RAW-SHELL-NS01','RAW-SHELL-NS03'):
    sys.path.insert(0,str(base/name))
from shell01 import Grid,check
from pair03 import diag

CASES={
 '96-80':'3db5cfbb3ff8c3aa03af24964eaeee335bf26db0456df74b183db486b0e65060',
 '96-160':'b7c3f79a8280985acc9ee9a9709696d8ad1b93b2fec8ca283a9d6bcf39cbc6df',
 '128-80':'34c507117537debb92bd2caf628b3235b94a30ab756b05c62df2e617893ba98e',
}

def exact():
    r=Random(2026121410); checks=0
    cost=lambda d,j:j*j/(4*d) if d else F(0)
    for i in range(3000):
        ds=[F(r.randrange(0,20),r.randrange(1,9)) for _ in range(12)]
        js=[2*d*F(r.randrange(-12,13),r.randrange(1,9)) for d in ds]
        D,J=sum(ds),sum(js); C=sum(cost(d,j) for d,j in zip(ds,js))
        positive=[k for k,j in enumerate(js) if j>0]; nonpos=[k for k,j in enumerate(js) if j<=0]
        Cp=sum(cost(ds[k],js[k]) for k in positive)
        Q=sum(ds[k]*(1-js[k]/(2*ds[k]))**2 for k in positive)
        L=sum(ds[k]-js[k] for k in nonpos)
        assert Cp-Q-L==J-D; checks+=1
        groups=[[k for k in range(len(ds)) if k%2==s and (js[k]>0)==p] for s in (0,1) for p in (False,True)]
        Cg=sum(cost(sum(ds[k] for k in g),sum(js[k] for k in g)) for g in groups)
        floor=cost(D,J)
        assert C>=Cg>=floor; checks+=1
        if D:
            avg=J/(2*D)
            vb=sum(sum(ds[k] for k in g)*(sum(js[k] for k in g)/(2*sum(ds[k] for k in g))-avg)**2 for g in groups if sum(ds[k] for k in g))
            assert Cg-floor==vb; checks+=1
        else:
            assert J==0 and C==0; checks+=1
        assert C-floor==(Cg-floor)+(C-Cg); checks+=1
    return checks

def cost(d,j):
    d=np.asarray(d); j=np.asarray(j)
    return np.divide(j*j,4*d,out=np.zeros_like(d,dtype=float),where=d>0)

def replay(g,u,nu,K,old):
    N=g.nonlin(u); E=g.shell(u,u)/2; T=g.shell(u,N)
    row=diag(E,T,nu,K); c=nu**2/(16*K); M=row['B']+c
    w=row['A']/(row['A']+c/2); p=row['P']; d0=row['s']*(1-w)
    q=1. if p==0 else 1+3*p/d0 if p<=d0 else 4+12*(p-d0)/w
    U,W,H=[np.clip((g.x/z**2-1)/3,0.,1.) for z in (K/2,K,2*K)]
    G=w*H+d0*W-p*U;m=(g.x-q*K*K)*G
    assert m.min()>-1e-9;m=np.maximum(m,0.)
    lo=0
    while 64*(lo+1)**5<K**4:lo+=1
    b=u*(g.x>lo); Nb=g.nonlin(b)
    v=np.sqrt(nu*m/M)*b
    f=np.divide(G,np.sqrt(m),out=np.zeros_like(G),where=m>0)*Nb/(2*np.sqrt(nu*M))
    dd=g.shell(v,v); jj=2*g.shell(v,f); ss=g.shell(f,f)
    xx=np.arange(len(dd),dtype=float)
    Ux=g.shell(b,b); Tx=g.shell(b,Nb)
    Gx=w*np.clip((xx/(2*K)**2-1)/3,0.,1.)+d0*np.clip((xx/K**2-1)/3,0.,1.)-p*np.clip((xx/(K/2)**2-1)/3,0.,1.)
    mx=np.maximum((xx-q*K*K)*Gx,0.)
    D,J,S=map(float,(dd.sum(),jj.sum(),ss.sum()))
    cc=cost(dd,jj); total_cost=float(cc.sum()); minimum=float(cost(D,J)); radial=total_cost-minimum
    # Match the saved diagnostic before interpreting a new split.
    errors=[check(a,old[k],1e-8) for a,k in [(p,'P'),(D,'D'),(J,'J'),(S,'S'),(radial,'radial')]]
    errors.extend([check(float(Tx.sum()),0.,1e-8),check(float(np.max(abs(dd-nu*mx*Ux/M))),0.,1e-8),check(float(np.max(abs(jj-Gx*Tx/M))),0.,1e-8)])
    pos=jj>0; neg=jj<0
    Cp=float(cc[pos].sum()); Cn=float(cc[neg].sum())
    alpha=np.divide(jj,2*dd,out=np.zeros_like(dd),where=dd>0)
    # Stable algebraic evaluation of the square: sum(D-J+C) on positive groups.
    positive_slack=float((dd[pos]-jj[pos]+cc[pos]).sum())
    nonpositive_loss=float((dd[~pos]-jj[~pos]).sum())
    assert positive_slack>=-1e-9
    errors.append(check(Cp-positive_slack-nonpositive_loss,J-D,1e-8))
    threshold=1e-12*max(1.,float(abs(jj).sum()))
    groups={
        'receiver_feed':(Gx>0)&(jj>threshold),
        'donor_depletion':(Gx<0)&(jj>threshold),
        'receiver_depletion':(Gx>0)&(jj< -threshold),
        'donor_feed':(Gx<0)&(jj< -threshold),
    }
    groups['unresolved_or_neutral']=~np.logical_or.reduce(list(groups.values()))
    assert np.all(sum(mask.astype(int) for mask in groups.values())==1)
    summary={}
    for name,mask in groups.items():
        d,j,cost_x=map(float,(dd[mask].sum(),jj[mask].sum(),cc[mask].sum()))
        summary[name]=dict(D=d,J=j,net=j-d,cost=cost_x,group_min=float(cost(d,j)),shells=int(np.count_nonzero(mask&(dd>0))))
    group_min=sum(r['group_min'] for r in summary.values())
    between=group_min-minimum; within=total_cost-group_min
    assert min(between,within)>=-1e-8*max(1.,S)
    errors.append(check(between+within,radial,1e-8))
    var=dd*(alpha-J/(2*D))**2 if D>0 else np.zeros_like(dd)
    errors.append(check(float(var.sum()),radial,1e-8))
    # Radial coefficient independently from the projected nonlinear transfer; avoid root/zero denominators.
    safe=(dd>1e-14*max(D,1e-300))&(abs(xx-q*K*K)>1e-10)
    alt=np.divide(Tx,2*nu*(xx-q*K*K)*Ux,out=np.zeros_like(dd),where=safe)
    alpha_defect=float(np.max(abs(alpha[safe]-alt[safe])/(1+abs(alpha[safe])))) if np.any(safe) else 0.
    assert alpha_defect<1e-7
    rows=[dict(x=int(x),G=float(Gx[x]),T=float(Tx[x]),D=float(dd[x]),J=float(jj[x]),cost=float(cc[x]),alpha=float(alpha[x]),variance=float(var[x])) for x in np.nonzero((dd>0)|(ss>0))[0]]
    top=sorted(rows,key=lambda a:a['variance'],reverse=True)[:6]
    out=dict(P=p,D=D,J=J,S=S,radial=radial,minimum=minimum,radial_cost=total_cost,positive_cost=Cp,negative_cost=Cn,positive_slack=positive_slack,nonpositive_loss=nonpositive_loss,between_channels=between,within_channels=within,groups=summary,threshold=threshold,alpha_defect=alpha_defect,max_defect=max(errors),top=top)
    return out,rows

def main():
    a=argparse.ArgumentParser();a.add_argument('--root',required=True,type=Path);a.add_argument('--out',required=True,type=Path);opt=a.parse_args()
    count=exact(); assert count==12000
    fields=[]; shell_rows=[]
    for tag,digest in CASES.items():
        path=opt.root/f'{tag}.zip'
        with path.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==digest
        with zipfile.ZipFile(path) as z:
            assert z.testzip() is None
            names=[n for n in z.namelist() if n.endswith('spatial09.json')];assert len(names)==1
            old=json.loads(z.read(names[0])); ns=sorted(n for n in z.namelist() if n.endswith('.npz'));assert len(ns)==3
            for name in ns:
                with np.load(io.BytesIO(z.read(name)),allow_pickle=False) as dat:
                    u=dat['v'];n=int(dat['n']);nu=float(dat['nu']);t=float(dat['t']);dt=float(dat['dt'])
                g=Grid(n);assert u.shape==g.k.shape and abs(nu-.003)<1e-12 and np.max(abs(u-g.proj(u)))<1e-10
                match=[r for r in old['rows'] if abs(r['t']-t)<1e-12];assert len(match)==1
                row,shells=replay(g,u,nu,8,match[0]);row.update(tag=tag,n=n,dt=dt,t=t)
                fields.append(row);shell_rows.append(dict(tag=tag,t=t,rows=shells))
                print('NS10_FIELD',json.dumps(row,allow_nan=False),flush=True)
    assert len(fields)==9
    summary=dict(exact_checks=count,fields=len(fields),max_defect=max(r['max_defect'] for r in fields),max_alpha_defect=max(r['alpha_defect'] for r in fields),global_R3='OPEN',scope='9 frozen periodic fields, not time integral or new DNS')
    opt.out.write_text(json.dumps(dict(summary=summary,fields=fields,shell_rows=shell_rows),indent=2,allow_nan=False)+'\n')
    print('NS10_FINAL',json.dumps(summary,allow_nan=False),flush=True)
if __name__=='__main__':main()
