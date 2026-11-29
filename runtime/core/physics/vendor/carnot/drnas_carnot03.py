#!/usr/bin/env python3
"""CARNOT-03: ideal finite three-bit thermal state + degenerate memory.
All 8! reversible permutations, 128 seeded initial product states.
Thermal marginals, arbitrary memory probability; no Carnot or entropy filter.
Reset cost lower bound assumes isothermal restoration at Tc of memory marginal;
restoring full product state can cost more. Energies in E/k_B (K), entropies in k_B.
"""
import numpy as np, itertools, json, time
from pathlib import Path
P=np.array(list(itertools.permutations(range(8))),dtype=np.int16)
TH=600.;TC=300.;TOL=1e-8; SEED=2026112703;N=128
bits=np.array(list(itertools.product([0,1],repeat=3)))
def h(p):
    p=np.clip(p,0,1); q=1-p
    return -(p*np.log(np.clip(p,1e-300,None))+q*np.log(np.clip(q,1e-300,None)))
def D(p,q):
    p=np.clip(p,0,1); return p*np.log(np.clip(p,1e-300,None)/q)+(1-p)*np.log(np.clip(1-p,1e-300,None)/(1-q))
def run():
    rng=np.random.default_rng(SEED); t=time.perf_counter()
    counts=dict(protocols=0,engines=0,apparent_above_carnot=0,above_with_nonnegative_Qc=0,above_with_memory_marginal_unchanged=0,above_without_memory_entropy_increase=0,above_after_memory_free_energy_accounting=0,engine_memory_unchanged=0)
    maxres=0; best=None
    for i in range(N):
        eh=TH*np.exp(rng.uniform(np.log(.05),np.log(5)));ec=TC*np.exp(rng.uniform(np.log(.05),np.log(5)))
        ph=1/(1+np.exp(eh/TH));pc=1/(1+np.exp(ec/TC));pm=0. if i%4==0 else (.5 if i%4==1 else rng.uniform(0,.5))
        probs=np.prod(np.where(bits==1,np.array([ph,pc,pm]),1-np.array([ph,pc,pm])),axis=1)
        final=probs[P]; pH=final[:,4:].sum(axis=1); pC=final[:,[2,3,6,7]].sum(axis=1); pM=final[:,1::2].sum(axis=1)
        qh=eh*(ph-pH); qc=ec*(pC-pc); w=qh-qc; excess=w-.5*qh; deltaSm=h(pM)-h(pm)
        # Joint entropy unchanged; final total correlation relative to all marginals.
        corr=h(pH)+h(pC)+h(pM)-(h(ph)+h(pc)+h(pm)); dH=D(pH,ph);dC=D(pC,pc)
        residual=-qh/TH+qc/TC-(dH+dC+corr-deltaSm)
        maxres=max(maxres,float(np.max(np.abs(residual))))
        engine=(qh>TOL)&(w>TOL); above=engine&(excess>TOL); same=np.abs(pM-pm)<TOL; nonneg=qc>=-TOL; net_excess=excess-TC*deltaSm
        for k,v in [('protocols',len(P)),('engines',engine.sum()),('apparent_above_carnot',above.sum()),('above_with_nonnegative_Qc',(above&nonneg).sum()),('above_with_memory_marginal_unchanged',(above&same).sum()),('above_without_memory_entropy_increase',(above&(deltaSm<=TOL)).sum()),('above_after_memory_free_energy_accounting',(engine&(net_excess>TOL)).sum()),('engine_memory_unchanged',(engine&same).sum())]:counts[k]+=int(v)
        if (above&nonneg).any():
            j=int(np.argmax(np.where(above&nonneg,excess,-np.inf)))
            if best is None or excess[j]>best['excess_K']:
                best=dict(initial_probabilities=probs.tolist(),final_probabilities=final[j].tolist(),permutation=P[j].tolist(),eh_K=eh,ec_K=ec,initial_marginals=[ph,pc,pm],final_marginals=[float(pH[j]),float(pC[j]),float(pM[j])],Qh_K=float(qh[j]),Qc_K=float(qc[j]),W_K=float(w[j]),eta=float(w[j]/qh[j]),excess_K=float(excess[j]),delta_S_memory=float(deltaSm[j]),ideal_memory_restoration_free_energy_K=float(TC*deltaSm[j]),net_excess_K=float(net_excess[j]))
    example_p=.4; e=TH*np.log(1.5); qh=e*example_p; reset=TC*h(example_p)
    out=dict(seed=SEED,initial_states=N,permutations_per_state=len(P),Th=TH,Tc=TC,counts=counts,max_identity_residual=maxres,best_conventional=best,simple_memory_example=dict(Qh_K=qh,Qc_K=0,W_K=qh,efficiency=1.,memory_initial_excitation=0.,memory_final_excitation=example_p,min_isothermal_reset_work_K=reset,net_work_K=qh-reset),runtime_s=time.perf_counter()-t)
    Path(__file__).with_name('drnas_carnot03_results.json').write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,indent=2))
if __name__=='__main__':run()
