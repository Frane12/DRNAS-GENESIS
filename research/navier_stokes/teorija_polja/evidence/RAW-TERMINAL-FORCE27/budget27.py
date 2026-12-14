"""Terminal Duhamel vector and frequencywise quadratic forcing ledger."""
import json, math
from pathlib import Path
import numpy as np
from check27 import NS,CUTS,NU,T
WINDOWS=[0.,.025,.04]
def run(n,dt,seed):
    m=NS(n); u=m.initial(seed); steps=round(T/dt); dt=T/steps
    starts=[round(a/dt) for a in WINDOWS]; assert all(abs(j*dt-a)<1e-12 for j,a in zip(starts,WINDOWS))
    impulses=[np.zeros_like(u) for _ in starts]; budgets=[np.zeros_like(m.s) for _ in starts]; endpoints=[None for _ in starts]; heat_s=[]; maxedge=0.; div=0.
    for j in range(steps+1):
        t=j*dt; e=np.sum(abs(u)**2,axis=0); maxedge=max(maxedge,float(np.sum(e*m.s**2*(np.max(abs(m.k),axis=0)>=int(n/3)-1))/np.sum(e*m.s**2)));div=max(div,float(np.max(abs(np.sum(m.k*u,axis=0)))))
        for k,ja in enumerate(starts):
            if j==ja:endpoints[k]=np.exp(-NU*(T-t)*m.s)*u.copy()
        if j==steps:break
        def stage(z,s):
            N=m.N(z);return N-NU*m.s*z,N,np.exp(-NU*(T-s)*m.s)*N
        a,N1,f1=stage(u,t);b,N2,f2=stage(u+dt*a/2,t+dt/2);c,N3,f3=stage(u+dt*b/2,t+dt/2);d,N4,f4=stage(u+dt*c,t+dt)
        ii=dt*(f1+2*f2+2*f3+f4)/6
        bb=dt*np.sum(abs(N1)**2+2*abs(N2)**2+2*abs(N3)**2+abs(N4)**2,axis=0)/6
        for k,ja in enumerate(starts):
            if j>=ja:impulses[k]+=ii;budgets[k]+=bb
        u=m.proj(u+dt*(a+2*b+2*c+d)/6)
    def moment(v):return np.sum(m.w*np.sum(abs(v)**2,axis=0),axis=(1,2,3))
    results=[];maxdef=0.;caprat=[];radial=[]
    for k,a in enumerate(WINDOWS):
        gap=u-endpoints[k];I=impulses[k]; err=np.sqrt(moment(gap-I));normgap=np.sqrt(moment(gap));normend=np.sqrt(moment(u));normstart=np.sqrt(moment(endpoints[k]));
        rr=np.divide(1,m.r,out=np.zeros_like(m.r),where=m.r>0); chi=m.s[None,...]/(m.s[None,...]+CUTS[:,None,None,None]**2)*(-np.expm1(-2*NU*(T-a)*m.s));B=np.sum(chi*rr*budgets[k],axis=(1,2,3));bound=np.sqrt(B/(2*NU));assert np.all(normgap<=bound+1e-10)
        caprat.extend((normgap/bound).tolist());radial.extend((abs(normend-normstart)/normgap).tolist());maxdef=max(maxdef,float(np.max(err)))
        results.append(dict(a=a,U0=normstart.tolist(),UT=normend.tolist(),signed_increment=(normend-normstart).tolist(),vector_gap=normgap.tolist(),force_budget=B.tolist(),gap_upper=bound.tolist(),quadrature_defect=err.tolist(),coherence=(normgap/bound).tolist(),radial=(abs(normend-normstart)/normgap).tolist()))
    return dict(n=n,dt=dt,seed=seed,windows=results,checks=len(WINDOWS)*len(CUTS),max_vector_ledger_defect=maxdef,max_gap_over_bound=max(caprat),min_gap_over_bound=min(caprat),median_gap_over_bound=float(np.median(caprat)),max_radial_fraction=max(radial),median_radial_fraction=float(np.median(radial)),max_edge=maxedge,div=div)
if __name__=='__main__':
    cases=[(24,.005,1),(24,.005,-1),(32,.005,1),(32,.005,-1),(32,.0025,1),(32,.0025,-1),(24,.005,41628),(32,.005,41628)]
    out=dict(cuts=CUTS.tolist(),nu=NU,T=T,windows=WINDOWS,cases=[])
    for c in cases:
        d=run(*c);out['cases'].append(d);print({k:d[k] for k in ['n','dt','seed','checks','max_vector_ledger_defect','max_gap_over_bound','median_radial_fraction','max_radial_fraction']},flush=True)
        Path(__file__).with_name('budget.json').write_text(json.dumps(out,indent=2))
