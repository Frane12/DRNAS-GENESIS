#!/usr/bin/env python3
"""CARNOT-02: autonomous finite two-qubit work-extraction search, not CORE integration.
All energies in E/k_B (K), entropies in k_B, logs natural. Only initial local
states are Gibbs; joint states may be correlated. Global unitary, cyclic
Hamiltonian control, ideal average work accounting. No cyclic reset assumed.
No entropy/Carnot filter in candidate generation. All 24 spectral permutations.
"""
import numpy as np, json, itertools, time
from pathlib import Path
P=np.array(list(itertools.permutations(range(4))))
TH,TC=600.,300.
SEED=2026112702
N=50000
TOL=1e-8

def H(p):
    return -np.sum(np.where(p>0,p*np.log(np.clip(p,1e-300,None)),0),axis=-1)
def h(p): return H(np.stack([1-p,p],axis=-1))
def D(p,q):
    a=np.stack([1-p,p],axis=-1); b=np.stack([1-q,q],axis=-1)
    return np.sum(np.where(a>0,a*(np.log(np.clip(a,1e-300,None))-np.log(b)),0),axis=-1)
def search(name,eh,ec,ph,pc,diag,spectrum,coherence=None):
    # basis 00,01,10,11. Each output is a permutation of the input eigenvalues.
    final=spectrum[:,P]; pH=final[:,:,2]+final[:,:,3]; pC=final[:,:,1]+final[:,:,3]
    qh=eh[:,None]*(ph[:,None]-pH); qc=ec[:,None]*(pC-pc[:,None]); w=qh-qc
    engine=(qh>TOL)&(w>TOL); conventional=engine&(qc>=-TOL)
    eta=np.divide(w,qh,out=np.zeros_like(w),where=engine)
    bound=1-TC/TH; excess=w-bound*qh; above=engine&(excess>TOL)
    sJoint=H(spectrum); i0=h(ph)+h(pc)-sJoint
    i1=h(pH)+h(pC)-sJoint[:,None]; di=i1-i0[:,None]
    dh=D(pH,np.broadcast_to(ph[:,None],pH.shape)); dc=D(pC,np.broadcast_to(pc[:,None],pC.shape))
    resid=-qh/TH+qc/TC-(dh+dc+di)
    gap=excess+TC*di  # must be -TC*(dh+dc)
    best=None; maxidx=None
    if above.any():
        # Optimize actual excess work, not unstable ratios with tiny heat input.
        i,j=np.unravel_index(np.argmax(np.where(above,excess,-np.inf)),excess.shape)
        best=dict(index=int(i),permutation=P[j].tolist(),eh_K=float(eh[i]),ec_K=float(ec[i]),ph=float(ph[i]),pc=float(pc[i]),initial_diagonal=diag[i].tolist(),initial_spectrum=spectrum[i].tolist(),final_diagonal=final[i,j].tolist(),coherence=None if coherence is None else coherence[i].tolist(),Qh_over_kB=float(qh[i,j]),Qc_over_kB=float(qc[i,j]),W_over_kB=float(w[i,j]),eta=float(eta[i,j]),excess_W_over_kB=float(excess[i,j]),I_initial=float(i0[i]),I_final=float(i1[i,j]),D_h=float(dh[i,j]),D_c=float(dc[i,j]),delta_I=float(di[i,j]),resource_upper_bound_over_kB=float(-TC*di[i,j]))
    return dict(family=name,initial_states=len(eh),protocols=int(final.shape[0]*final.shape[1]),work_engines=int(engine.sum()),conventional_engines=int(conventional.sum()),apparent_above_carnot=int(above.sum()),above_with_nonnegative_Qc=int((above&conventional).sum()),above_without_consuming_correlations=int((above&(di>=-TOL)).sum()),resource_bound_violations=int((engine&(gap>TOL)).sum()),max_abs_entropy_identity_residual=float(np.max(np.abs(resid))),max_eta_conventional=float(np.max(np.where(conventional,eta,0))),min_relative_entropy=float(min(dh.min(),dc.min())),best_excess=best)

def main():
    t=time.perf_counter(); rng=np.random.default_rng(SEED)
    eh=TH*np.exp(rng.uniform(np.log(.03),np.log(8),N)); ec=TC*np.exp(rng.uniform(np.log(.03),np.log(8),N)); ph=1/(1+np.exp(eh/TH)); pc=1/(1+np.exp(ec/TC))
    def diag(t):return np.stack([1-ph-pc+t,pc-t,ph-t,t],axis=1)
    prod=diag(ph*pc); cor=diag(rng.uniform(np.maximum(0,ph+pc-1),np.minimum(ph,pc)))
    # Real X-state coherence. Each 2x2 block remains positive by construction.
    c0=rng.uniform(-1,1,N)*np.sqrt(cor[:,0]*cor[:,3]); c1=rng.uniform(-1,1,N)*np.sqrt(cor[:,1]*cor[:,2]); R=np.zeros((N,4,4)); R[:,np.arange(4),np.arange(4)]=cor; R[:,0,3]=R[:,3,0]=c0;R[:,1,2]=R[:,2,1]=c1
    spec=np.linalg.eigvalsh(R); assert spec.min()>-1e-12; spec=np.maximum(spec,0)
    results=[search('independent_Gibbs',eh,ec,ph,pc,prod,prod),search('classical_correlated',eh,ec,ph,pc,cor,cor),search('quantum_X_state',eh,ec,ph,pc,cor,spec,np.stack([c0,c1],axis=1))]
    # Simple human-readable example: thermal marginals (p=.4), anticorrelation.
    # Swap |00> and |10>, leaving cold local marginal exactly unchanged.
    p=.4; eh0=TH*np.log((1-p)/p); ec0=TC*np.log((1-p)/p); initial=np.array([.2,.4,.4,0]); final=initial[[2,1,0,3]]; qh=eh0*.2; qc=0.; w=qh
    i0=h(p)*2-H(initial); i1=h(.2)+h(.4)-H(final); dh=D(.2,p)
    # exact reverse of this ideal operation restores the starting state, consuming the extracted average work.
    ex=dict(Th=TH,Tc=TC,p_hot=p,p_cold=p,eh_K=eh0,ec_K=ec0,initial=initial.tolist(),final=final.tolist(),Qh_over_kB=qh,Qc_over_kB=qc,W_over_kB=w,eta=1.,carnot=.5,I_initial=i0,I_final=i1,delta_I=i1-i0,D_h=dh,resource_upper_bound_over_kB=-TC*(i1-i0),reverse_work_input_over_kB=w,net_work_exact_reverse=0.)
    out=dict(seed=SEED,initial_states_per_family=N,temperature_H=TH,temperature_C=TC,results=results,simple_example=ex,runtime_s=time.perf_counter()-t); Path(__file__).with_name('drnas_carnot02_results.json').write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,indent=2))
if __name__=='__main__':main()
