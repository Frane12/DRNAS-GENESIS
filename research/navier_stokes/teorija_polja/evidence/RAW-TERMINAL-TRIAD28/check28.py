"""RAW-TERMINAL-TRIAD28: periodic retained-PDE replay; no R3 certificate."""
import json, math, sys
from pathlib import Path
import numpy as np
from parent27 import NS, CUTS, NU, T, cross
LS=[1.,1.5,2.1]; RS=[2.,4.]; WINDOWS=[0.,.025,.04]
CASES=[(24,.005,1),(24,.005,-1),(32,.005,1),(32,.005,-1),(32,.0025,-1),(24,.005,41628),(32,.005,41628),(32,.0025,41628)]

def check_scalar():
    rng=np.random.default_rng(41629); n=20000
    p=rng.normal(size=(n,3))*10**rng.uniform(-4,4,size=(n,1));q=rng.normal(size=(n,3))*10**rng.uniform(-4,4,size=(n,1)); K=10**rng.uniform(-4,4,n)
    w=lambda r:r**1.5/np.hypot(r,K)
    a,b,c=map(lambda z:w(np.linalg.norm(z,axis=1)),[p,q,p+q])
    rat=c/(np.sqrt(2)*(a+b)); assert max(rat)<=1+1e-13
    r=np.geomspace(1e-10,1,1000); w1=lambda r:r**1.5/np.hypot(r,1.)
    edge=w1(2*r)/(np.sqrt(2)*2*w1(r));assert np.max(edge)<=1+1e-13
    return dict(random_triads=n,max_ratio=float(max(rat)),parallel_cases=len(r),max_parallel_ratio=float(max(edge)))

def run(n,dt,seed):
    m=NS(n); u=m.initial(seed); steps=round(T/dt); dt=T/steps
    start=[round(a/dt) for a in WINDOWS]; assert all(abs(j*dt-a)<1e-12 for j,a in zip(start,WINDOWS))
    r=m.r; s=m.s; rr=np.divide(1,r,out=np.zeros_like(r),where=r>0)
    l_masks=[r<=L for L in LS]; o_masks=[r<=R for R in RS]
    counts=[int(np.count_nonzero(mask&m.mask)) for mask in l_masks]
    channels=1+2*len(LS)
    impulse=np.zeros((len(WINDOWS),channels,*u.shape),dtype=complex)
    budgets=np.zeros((len(WINDOWS),channels,*s.shape),dtype=float)
    max_E=[0.]*len(start); max_H=np.zeros((len(start),len(CUTS)))
    endpoint=[None]*len(start)
    counts_stage=0; ratio_in=0.; ratio_out=0.; max_split=0.; max_independent=0.; max_edge=0.;max_div=0.; max_force_low_discrete=0.
    def moment(v):return np.sum(m.w*np.sum(abs(v)**2,axis=0),axis=(1,2,3))
    def stage(u,t,step_i,independent=False):
        nonlocal counts_stage,ratio_in,ratio_out,max_split,max_independent,max_edge,max_div,max_force_low_discrete
        N=m.N(u); vals=[N];ee=np.sum(abs(u)**2,axis=0);E=float(ee.sum()/2);H=np.sum(m.w*ee,axis=(1,2,3))/2
        for i,mask in enumerate(l_masks):
            h=u*(~mask); NH=m.N(h); NL=N-NH; vals.extend([NH,NL]);max_split=max(max_split,float(np.max(abs(N-NL-NH))))
            if independent:
                l=u*mask;lp=m.phys(l);hp=m.phys(h)
                def adv(a,b):
                    terms=sum(a[j]*m.phys(1j*m.k[j]*b) for j in range(3))
                    return -m.proj(m.fft(terms))
                nh2=adv(hp,h);nl2=adv(lp,u)+adv(hp,l)
                max_independent=max(max_independent,float(np.max(abs(NH-nh2))),float(np.max(abs(NL-nl2))))
            density=np.sum(abs(NL)**2,axis=0)*rr**2
            low_force=np.sum(m.w*density,axis=(1,2,3));l1=float(np.sum(np.sqrt(ee)[mask]))
            cap=64*l1*l1*H;coarse=128*counts[i]*E*H
            assert np.all(low_force<=cap+2e-12);assert np.all(cap<=coarse+2e-12)
            ratio_in=max(ratio_in,float(np.max(low_force/(cap+1e-300))))
            max_force_low_discrete=max(max_force_low_discrete,float(np.max(low_force/(coarse+1e-300))))
            nh=np.sum(abs(NH)**2,axis=0)*rr**2; eh=float(ee[~mask].sum()/2)
            for om in o_masks:
                actual=np.sum(m.w*nh*om,axis=(1,2,3)); ocap=4*eh*eh*np.sum(m.w*om,axis=(1,2,3)); assert np.all(actual<=ocap+2e-12)
                ratio_out=max(ratio_out,float(np.max(actual/(ocap+1e-300))))
            counts_stage+=len(CUTS)*(1+len(RS))
        max_div=max(max_div,float(np.max(abs(np.sum(m.k*u,axis=0)))))
        max_edge=max(max_edge,float(np.sum(ee*s**2*(np.max(abs(m.k),axis=0)>=int(n/3)-1))/max(np.sum(ee*s**2),1e-300)))
        for k,ja in enumerate(start):
            if step_i>=ja:
                max_E[k]=max(max_E[k],E);max_H[k]=np.maximum(max_H[k],H)
        return N-NU*s*u,np.array(vals)
    for j in range(steps+1):
        t=j*dt
        for k,ja in enumerate(start):
            if j==ja:endpoint[k]=np.exp(-NU*(T-t)*s)*u.copy()
        a,na=stage(u,t,j,independent=(j==0 or j==steps))
        if j==steps:break
        b,nb=stage(u+dt*a/2,t+dt/2,j);c,nc=stage(u+dt*b/2,t+dt/2,j);d,nd=stage(u+dt*c,t+dt,j)
        ints=dt*(np.exp(-NU*(T-t)*s)*na+2*np.exp(-NU*(T-t-dt/2)*s)*(nb+nc)+np.exp(-NU*(T-t-dt)*s)*nd)/6
        squares=dt*np.sum(abs(na)**2+2*abs(nb)**2+2*abs(nc)**2+abs(nd)**2,axis=1)/6
        for k,ja in enumerate(start):
            if j>=ja:impulse[k]+=ints;budgets[k]+=squares
        u=m.proj(u+dt*(a+2*b+2*c+d)/6)
    results=[];max_vector=0.;max_split_integral=0.;max_triangle_ratio=0.;max_budget_ratio=0.;max_low_cap_ratio=0.;max_lowout_cap_ratio=0.
    for k,a in enumerate(WINDOWS):
        dur=T-a; kern=m.w*rr**2*(-np.expm1(-2*NU*dur*s)); gap=u-endpoint[k]; max_vector=max(max_vector,float(np.max(np.sqrt(moment(gap-impulse[k,0])))))
        def B(arr,mask=1):return np.sum(kern*arr*mask,axis=(1,2,3))
        full=B(budgets[k,0]); fullgap=np.sqrt(moment(gap)); assert np.all(fullgap<=np.sqrt(full/(2*NU))+1e-10)
        for i,L in enumerate(LS):
            ih=1+2*i; il=ih+1;bl=B(budgets[k,il]); capl=128*counts[i]*max_E[k]*max_H[k]*dur; assert np.all(bl<=capl+1e-12)
            max_low_cap_ratio=max(max_low_cap_ratio,float(np.max(bl/(capl+1e-300))))
            for R,om in zip(RS,o_masks):
                bo=B(budgets[k,ih],om);bh=B(budgets[k,ih],~om);capo=4*max_E[k]**2*dur*np.sum(m.w*(-np.expm1(-2*NU*dur*s))*om,axis=(1,2,3));assert np.all(bo<=capo+1e-12)
                max_lowout_cap_ratio=max(max_lowout_cap_ratio,float(np.max(bo/(capo+1e-300))))
                budget_sum=np.sqrt(bl)+np.sqrt(bo)+np.sqrt(bh);assert np.all(np.sqrt(full)<=budget_sum+1e-11);max_triangle_ratio=max(max_triangle_ratio,float(np.max(np.sqrt(full)/(budget_sum+1e-300))))
                parts=[impulse[k,il],impulse[k,ih]*om,impulse[k,ih]*(~om)]; pg=[np.sqrt(moment(p)) for p in parts];defect=np.sqrt(moment(impulse[k,0]-sum(parts)));max_split_integral=max(max_split_integral,float(np.max(defect)))
                for g,bud in zip(pg,[bl,bo,bh]):
                    assert np.all(g<=np.sqrt(bud/(2*NU))+1e-10);max_budget_ratio=max(max_budget_ratio,float(np.max(g/(np.sqrt(bud/(2*NU))+1e-300))))
                results.append(dict(a=a,L=L,R=R,K=CUTS.tolist(),full_budget=full.tolist(),low_input_budget=bl.tolist(),HH_low_output_budget=bo.tolist(),HH_high_output_budget=bh.tolist(),low_input_cap=capl.tolist(),HH_low_output_cap=capo.tolist(),gap_full=fullgap.tolist(),gap_parts=[x.tolist() for x in pg],HHH_over_full_sqrt_budget=(np.sqrt(bh)/(np.sqrt(full)+1e-300)).tolist()))
    return dict(n=n,dt=dt,seed=seed,stage_checks=counts_stage,window_checks=len(results)*len(CUTS),max_split=max_split,max_independent_advection_defect=max_independent,max_vector_ledger=max_vector,max_split_integral=max_split_integral,max_triangle_ratio=max_triangle_ratio,max_component_gap_over_budget=max_budget_ratio,max_pointwise_low_input_over_cap=ratio_in,max_pointwise_low_output_over_cap=ratio_out,max_low_input_over_discrete_coarse=max_force_low_discrete,max_integrated_low_input_over_cap=max_low_cap_ratio,max_integrated_low_output_over_cap=max_lowout_cap_ratio,max_Q_edge=max_edge,max_div=max_div,rows=results)
if __name__=='__main__':
    outfile=Path(__file__).with_name('result.json');out=dict(scope='normalized periodic Fourier Galerkin replay; R3 OPEN',scalar=check_scalar(),cases=[])
    for case in CASES:
        d=run(*case);out['cases'].append(d);print({k:v for k,v in d.items() if k!='rows'},flush=True);outfile.write_text(json.dumps(out,indent=2))
