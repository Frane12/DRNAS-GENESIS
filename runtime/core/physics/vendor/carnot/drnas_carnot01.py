#!/usr/bin/env python3
"""DRNAS CARNOT-01: standalone counterexample-search pilot, not CORE integration.
Requires numpy. Temperatures in kelvin; microscopic energies in units E/k_B (K).
No Carnot constraint is imposed on the microscopic candidate generators.
"""
import json, time
from pathlib import Path
import numpy as np
from fractions import Fraction

SEED=20261127
rng=np.random.default_rng(SEED)

def two_level(n=1_000_000):
    tc=rng.integers(200,501,n); th=tc+rng.integers(1,1001,n)
    eh=th*rng.uniform(.05,10,n); ec=eh*rng.uniform(.001,.999,n)
    ph=1/(1+np.exp(eh/th)); pc=1/(1+np.exp(ec/tc))
    qh=eh*(ph-pc); qc=-ec*(ph-pc); w=qh+qc
    eng=(qh>1e-10)&(w>1e-10)&(qc<0)
    eta=np.divide(w,qh,out=np.zeros(n),where=eng); bound=1-tc/th
    ids=np.flatnonzero(eng); i=ids[np.argmax((eta-bound)[ids])]
    return dict(candidates=n,engines=int(eng.sum()),violations=int(np.sum(eng&(eta>bound+1e-12))),closest=dict(Th=int(th[i]),Tc=int(tc[i]),eta=float(eta[i]),carnot=float(bound[i]),work_over_kB=float(w[i]),gap=float(bound[i]-eta[i])),max_energy_residual=float(np.max(np.abs(w-qh-qc))))

def networks(per_size=4000):
    tested=engines=violations=bad_energy=bad_stationarity=0; best=None; max_res=max_stat=0.; min_entropy=float('inf')
    for n in range(3,8):
        m=per_size; tc=rng.uniform(200,500,m); th=tc+rng.uniform(50,1000,m)
        E=rng.uniform(0,2,m*n).reshape(m,n)*th[:,None]; E[:,0]=0
        i,j=np.triu_indices(n,1); k=len(i)
        # 0 absent, 1 hot, 2 cold, 3 ideal work port; ring connected.
        typ=rng.choice(4,(m,k),p=[.30,.24,.23,.23]); ring=[int(np.flatnonzero((i==min(a,(a+1)%n))&(j==max(a,(a+1)%n)))[0]) for a in range(n)]
        typ[:,ring]=rng.integers(1,4,(m,n)); order=np.argsort(rng.random((m,n)),axis=1)
        for a in range(3): typ[np.arange(m),np.array(ring)[order[:,a]]]=a+1
        d=E[:,j]-E[:,i]; invT=np.where(typ==1,1/th[:,None],np.where(typ==2,1/tc[:,None],0.))
        g=np.exp(rng.uniform(-2,2,(m,k)))*(typ!=0)
        f=g*np.exp(-d*invT/2); b=g*np.exp(d*invT/2)
        A=np.zeros((m,n,n)); A[:,i,j]=f; A[:,j,i]=b; A[:,np.arange(n),np.arange(n)]=-A.sum(axis=2)
        B=A.transpose(0,2,1).copy(); B[:,-1,:]=1; rhs=np.zeros((m,n,1)); rhs[:,-1,0]=1
        p=np.linalg.solve(B,rhs)[:,:,0]; stat=np.max(np.abs(np.einsum('mi,mij->mj',p,A)),axis=1)
        current=p[:,i]*f-p[:,j]*b; flows=current*d
        qh=np.sum(np.where(typ==1,flows,0),axis=1); qc=np.sum(np.where(typ==2,flows,0),axis=1); w=-np.sum(np.where(typ==3,flows,0),axis=1)
        residual=np.abs(qh+qc-w); sig=-qh/th-qc/tc
        valid=(residual<1e-7)&(stat<1e-10)&(p.min(axis=1)>=-1e-12)
        eng=valid&(qh>1e-8)&(w>1e-8)&(qc<0); bound=1-tc/th; eta=np.divide(w,qh,out=np.zeros(m),where=eng)
        tested+=m; engines+=int(eng.sum()); violations+=int(np.sum(eng&(eta>bound+1e-8))); bad_energy+=int(np.sum(residual>=1e-7)); bad_stationarity+=int(np.sum(stat>=1e-10)); max_res=max(max_res,float(residual.max())); max_stat=max(max_stat,float(stat.max())); min_entropy=min(min_entropy,float(sig.min()))
        if eng.any():
            idx=np.flatnonzero(eng); a=idx[np.argmax((eta-bound)[idx])]; gap=float(bound[a]-eta[a]);
            if best is None or gap<best['gap']:
                best=dict(states=n,Th=float(th[a]),Tc=float(tc[a]),eta=float(eta[a]),carnot=float(bound[a]),gap=gap,entropy_rate=float(sig[a]),energy_residual=float(residual[a]),energies_over_kB=E[a].tolist(),edges=[dict(i=int(x),j=int(y),type=int(t),rate_forward=float(ff),rate_backward=float(bb)) for x,y,t,ff,bb in zip(i,j,typ[a],f[a],b[a]) if t],stationary=p[a].tolist(),Qh_over_kB=float(qh[a]),Qc_over_kB=float(qc[a]),W_over_kB=float(w[a]))
    return dict(candidates=tested,engines=engines,violations=violations,bad_energy=bad_energy,bad_stationarity=bad_stationarity,max_energy_residual=max_res,max_stationarity_residual=max_stat,min_entropy_rate=min_entropy,closest=best)

def exact():
    qh=1000; th=600; tc=300
    over=admitted=0
    for qc in range(qh+1):
        w=qh-qc; above=Fraction(w,qh)>1-Fraction(tc,th)
        entropy=Fraction(qc,tc)-Fraction(qh,th)
        over+=above; admitted+=above and entropy>=0
    # Two-stroke fluctuation control: gap ratio .4, above-Carnot nominal trajectory.
    ph=1/(1+np.exp(1)); pc=1/(1+np.exp(.8))
    return dict(candidates=1001,energy_only_supercarnot=over,supercarnot_with_nonnegative_entropy=admitted,example_55_percent_entropy=str(Fraction(450,300)-Fraction(1000,600)),hybrid_example=dict(heat=600,additional_ideal_work=400,work_out=700,efficiency=.7),fluctuation_control=dict(nominal_efficiency=.6,p_forward=float(ph*(1-pc)),p_reverse=float((1-ph)*pc),mean_work_over_hot_gap=float(.6*(ph-pc))))

if __name__=='__main__':
    t=time.perf_counter(); result=dict(seed=SEED,exact=exact(),two_level=two_level(),networks=networks()); result['runtime_s']=time.perf_counter()-t
    out=Path(__file__).with_name('drnas_carnot01_results.json'); out.write_text(json.dumps(result,indent=2)+'\n'); print(json.dumps(result,indent=2))
