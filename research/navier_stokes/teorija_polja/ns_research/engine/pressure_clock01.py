"""PRESSURE-CLOCK01: sampled moving-core pressure deficit, full unforced NS.
Separates retained pressure, Galerkin residual, moving cutoff and grid transport.
No continuum certificate or proof-memory writes.
"""
import argparse
import json
import math
from pathlib import Path
import numpy as np
from common import require, save
from capture_run import compute
import autoflag

LO,HI=.75,.90
def dot(x,y): return np.einsum('ni,ni->n',x,y)
def mv(A,x): return np.einsum('nij,nj->ni',A,x)
def sym(G): return .5*(G+G.transpose(0,2,1))
def curl_grad(G):
    return np.stack((G[:,2,1]-G[:,1,2],G[:,0,2]-G[:,2,0],G[:,1,0]-G[:,0,1]),axis=1)
def cutoff(s):
    z=np.clip((s-LO)/(HI-LO),0.,1.)
    return z*z*(3-2*z),6*z*(1-z)/(HI-LO)
def posmax(x): return float(max(0.,np.max(x)))

def metrics(ah,u,w,k,mask,q,nu):
    fft=lambda a: np.fft.fftn(a,axes=(-3,-2,-1),norm='forward')
    inv=lambda a: np.fft.ifftn(a,axes=(-3,-2,-1),norm='forward').real
    cross=lambda a,b: np.cross(a,b,axisa=0,axisb=0,axisc=0)
    r=np.sqrt(np.sum(w*w,axis=0)); M=float(r.max())
    require(M>0 and math.isfinite(M),'zero or invalid vorticity')
    idx=np.where(r>=LO*M)
    R=r[idx]; W=w[(slice(None),)+idx].T; U=u[(slice(None),)+idx].T
    xi=W/R[:,None]; psi,psip=cutoff(R/M)
    raw=fft(cross(u,w)); safe=np.where(q,q,1)
    # Rotational pressure P = p + |u|^2/2; retain the solver mask.
    p=(-1j*np.sum(k*raw,axis=0)/safe-fft(.5*np.sum(u*u,axis=0)))*mask
    p[0,0,0]=0
    N=(raw-k*np.sum(k*raw,axis=0)/safe)*mask
    rhs=N-nu*q*ah
    del raw,N
    G=np.empty((len(R),3,3)); Gt=np.empty_like(G)
    VG=np.empty_like(G); HP=np.empty_like(G); ADV=np.zeros_like(G)
    for i in range(3):
        for j in range(3):
            gh=1j*k[j]*ah[i]
            G[:,i,j]=inv(gh)[idx]
            Gt[:,i,j]=inv(1j*k[j]*rhs[i])[idx]
            VG[:,i,j]=inv(-nu*q*gh)[idx]
            HP[:,i,j]=inv(-k[i]*k[j]*p)[idx]
            for l in range(3):
                ADV[:,i,j]+=U[:,l]*inv(1j*k[l]*gh)[idx]
    DG=Gt+ADV
    S=sym(G); sx=mv(S,xi); a=dot(xi,sx); chi=sx-a[:,None]*xi
    wt=curl_grad(Gt); aw=curl_grad(ADV); Dw=wt+aw; vw=curl_grad(VG)
    Dxi=(Dw-xi*dot(xi,Dw)[:,None])/R[:,None]
    txi=(wt-xi*dot(xi,wt)[:,None])/R[:,None]
    adot=dot(xi,mv(sym(DG),xi))+2*dot(sx,Dxi)
    at=dot(xi,mv(sym(Gt),xi))+2*dot(sx,txi)
    h=dot(xi,mv(HP,xi)); chi2=dot(chi,chi)
    V=dot(xi,mv(sym(VG),xi))+2*dot(chi,vw)/R
    K=h-chi2-V
    grad_res=DG+G@G+HP-VG
    w_res=Dw-mv(S,W)-vw
    P=dot(xi,mv(sym(grad_res),xi))+2*dot(chi,w_res)/R
    Keff=K-P
    ledger_error=float(np.max(abs(adot+a*a+Keff)/(1+abs(adot)+a*a+abs(K)+abs(P))))
    curl_error=float(np.max(abs(curl_grad(G)-W))/max(1.,M))
    require(max(ledger_error,curl_error)<1e-9,'Riccati/curl identity')
    rt=dot(xi,wt); Dr=dot(xi,Dw)
    # Exact right derivative of max over this finite grid, not a continuum max.
    active=R==M; Mdot=float(np.max(rt[active]))
    near=R>=M*(1-1e-10)
    dpsi=psip*(Dr/M-R*Mdot/M**2)
    tpsi=psip*(rt/M-R*Mdot/M**2)
    # Also isolate the entry rate with the local vorticity projection removed.
    dpsi_phys=psip*((a*R+dot(xi,vw))/M-R*Mdot/M**2)
    entry=2*np.maximum(dpsi,0.)**2
    entry_phys=2*np.maximum(dpsi_phys,0.)**2
    Qraw=entry-psi*psi*K
    Qproj=entry-psi*psi*Keff
    Qphys_entry=entry_phys-psi*psi*K
    # Finite-grid Eulerian maximum has no automatic transport cancellation.
    KE=-at-a*a
    Qgrid=2*np.maximum(tpsi,0.)**2-psi*psi*KE
    ap=np.maximum(a,0.); b=psi*psi*ap
    bt=2*psi*tpsi*ap+psi*psi*np.where(a>0,at,np.where(a==0,np.maximum(at,0.),0.))
    Db=2*psi*dpsi*ap+psi*psi*np.where(a>0,adot,np.where(a==0,np.maximum(adot,0.),0.))
    A=float(b.max())
    Adot=float(np.max(bt[b==A]))
    if A==0: Adot=max(0.,Adot)
    # All fields outside cutoff support have b=0 and contribute zero.
    qm=posmax(Qproj); qg=posmax(Qgrid)
    err=max(posmax(Db+.5*b*b-np.maximum(Qproj,0.)),
            posmax(bt+.5*b*b-np.maximum(Qgrid,0.)))/(1+qm+qg+A*A)
    require(err<1e-9,'localized Young inequality')
    # The discrete maximum can move between mesh nodes; do not assume the
    # continuum maximum principle holds on the grid.
    log_rate=Mdot/M
    log_defect=max(0.,log_rate-A)
    rads=R*R
    out=dict(omega=M,Mdot=Mdot,near_tie_Mdot_spread=float(np.ptp(rt[near])),
             A=A,A_right_rate=Adot,A2=A*A,
             Q_pressure=posmax(Qraw),Q_pressure_unprojected_entry=posmax(Qphys_entry),
             Q_projected=qm,Q_grid=qg,Q_entry=posmax(entry),
             Q_entry_unprojected=posmax(entry_phys),
             Q_transport=posmax(bt-Db),Q_projection=posmax(psi*psi*P),
             pressure_deficit_normalized=posmax(Qraw)/M**2,
             grid_deficit_normalized=qg/M**2,
             max_log_rate=log_rate,max_log_defect=log_defect,
             inequality_relative_error=float(err),riccati_relative_error=ledger_error,
             curl_relative_error=curl_error,core_points=int(len(R)))
    for theta in (.75,.90):
        sel=R>=theta*M; weight=rads[sel]/rads[sel].sum()
        tag='core'+str(int(theta*100))
        out.update({tag+'_count':int(sel.sum()),
                    tag+'_K_min':float(K[sel].min()),
                    tag+'_K_weighted':float(weight@K[sel]),
                    tag+'_Keff_weighted':float(weight@Keff[sel]),
                    tag+'_K_positive_fraction':float(np.mean(K[sel]>0)),
                    tag+'_K_over_omega2_min':float(np.min(K[sel]/rads[sel])),
                    tag+'_K_over_omega2_weighted':float(weight@(K[sel]/rads[sel])),
                    tag+'_projection_abs_weighted':float(weight@abs(P[sel]))})
    require(all(math.isfinite(x) for x in out.values()),'nonfinite clock')
    return out

def selftest():
    n=24
    k=np.array(np.meshgrid(*[np.rint(np.fft.fftfreq(n,1/n))]*3,indexing='ij'))
    q=np.sum(k*k,axis=0); mask=np.max(abs(k),axis=0)<n/3
    x,y,z=np.meshgrid(*[2*np.pi*np.arange(n)/n]*3,indexing='ij')
    fft=lambda a: np.fft.fftn(a,axes=(-3,-2,-1),norm='forward')
    inv=lambda a: np.fft.ifftn(a,axes=(-3,-2,-1),norm='forward').real
    for u in (np.array([np.sin(y),0*y,0*y]),np.array([np.sin(z),np.cos(z),0*z])):
        ah=fft(u)*mask; w=inv(1j*np.cross(k,ah,axisa=0,axisb=0,axisc=0))
        v=metrics(ah,inv(ah),w,k,mask,q,.01)
        require(v['A']<1e-10 and v['Q_grid']<1e-8 and v['Q_projected']<1e-8 and v['Q_pressure']<1e-8,'analytic decay control')
    # Pure algebra stress test of the localized Young inequality.
    rng=np.random.default_rng(42)
    a=np.abs(rng.normal(size=2000)); K=rng.normal(size=2000)
    psi=rng.uniform(size=2000); dpsi=rng.normal(size=2000)
    b=psi*psi*a
    Db=-psi*psi*(a*a+K)+2*psi*a*dpsi
    bound=np.maximum(2*np.maximum(dpsi,0.)**2-psi*psi*K,0.)
    require(np.max(Db+.5*b*b-bound)<1e-12,'Young control')
    print('PRESSURE_CLOCK01_SELFTEST_PASS',flush=True)

def summarize(rows,report):
    t=np.array([r['t'] for r in rows])
    def dose(key):
        return float(np.trapezoid([r[key] for r in rows],t))
    A=np.array([r['A'] for r in rows]); Q=np.array([r['Q_grid'] for r in rows])
    # Quadrature consistency only, not a certified between-node estimate.
    cum=lambda v: np.r_[0.,np.cumsum(np.diff(t)*(v[1:]+v[:-1])/2)]
    residual=A-A[0]+cum(.5*A*A-Q)
    peak=max(rows,key=lambda r:r['omega'])
    final=rows[-1]
    doses={key:dose(key) for key in ('A','A2','Q_pressure','Q_pressure_unprojected_entry',
                                   'Q_projected','Q_grid','Q_entry','Q_entry_unprojected',
                                   'Q_transport','Q_projection','max_log_defect',
                                   'pressure_deficit_normalized','grid_deficit_normalized')}
    sampled_log_envelope=float(np.sqrt(2*t[-1]*(A[0]+doses['Q_grid']))+doses['max_log_defect'])
    return dict(scope='SAMPLED_ONLY',universal_bound='UNKNOWN',regularity_R3='OPEN',
                cutoff=[LO,HI],samples=len(rows),T_observed=float(t[-1]),initial=rows[0],
                peak=peak,final=final,dose=doses,
                sampled_grid_ledger_max_excess=posmax(residual),
                sampled_log_envelope=sampled_log_envelope,
                observed_log_growth=float(np.log(final['omega']/rows[0]['omega'])),
                max_riccati_error=max(r['riccati_relative_error'] for r in rows),
                max_young_error=max(r['inequality_relative_error'] for r in rows),
                max_tail=report['max_tail'],warning=report['warning'],native=report,
                note='Pressure is retained-mode pressure. Q_pressure uses actual discrete moving-core clock but omits strain projection residual. Q_grid includes grid transport through Eulerian derivatives. Trapezoid integrals are not continuum certificates.')

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--case',choices=['tg','mixed','random','shear','beltrami'],default='random')
    p.add_argument('--n',type=int,default=48);p.add_argument('--T',type=float,default=2.)
    p.add_argument('--nu',default='1/200');p.add_argument('--steps',type=int,default=800)
    p.add_argument('--amplitude',type=float,default=2.);p.add_argument('--seed',type=int,default=17)
    p.add_argument('--out',type=Path);p.add_argument('--selftest',action='store_true')
    a=p.parse_args()
    selftest()
    if a.selftest:return
    require(a.out is not None,'output required')
    rows=[]; base=autoflag.load_base(); original=base.run; old_loader=autoflag.load_base
    def wrapped(*args,**kwargs):
        observer=kwargs['observer']
        def audit(row,ah,u,w,sw,lap,k,mask,q,dt,nu):
            m=metrics(ah,u,w,k,mask,q,nu)
            m.update(t=float(row['t']),E=float(row['E']),Z=float(row['Z']))
            rows.append(m)
            observer(dict(row,clock_A=m['A'],clock_Q_pressure=m['Q_pressure'],
                          clock_Q_projected=m['Q_projected'],clock_Q_grid=m['Q_grid'],
                          clock_core90_K=m['core90_K_weighted']),
                     ah,u,w,sw,lap,k,mask,q,dt,nu)
        kwargs['observer']=audit
        return original(*args,**kwargs)
    autoflag.load_base=lambda:base; base.run=wrapped
    try:
        report=compute(a.out,dict(case=a.case,n=a.n,nu=a.nu,T=a.T,steps=a.steps,amplitude=a.amplitude,seed=a.seed))
    finally:
        base.run=original;autoflag.load_base=old_loader
        if rows and a.out.exists():
            (a.out/'pressure_clock_stream.jsonl').write_text(''.join(json.dumps(r,allow_nan=False)+'\n' for r in rows))
    require(len(rows)==a.steps+1,'truncated pressure clock')
    result=summarize(rows,report)
    save(a.out/'pressure_clock_report.json',result)
    print('PRESSURE_CLOCK01_RESULT '+json.dumps(result,allow_nan=False),flush=True)

if __name__=='__main__':main()
