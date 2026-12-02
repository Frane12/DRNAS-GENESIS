#!/usr/bin/env python3
"""NS-R3-03: amplified vortex feedback; finite periodic-box proxy only."""
import argparse, csv, hashlib, json
from pathlib import Path
import numpy as np
from scipy import fft

def cross(a,b):
    return np.stack((a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]))

def cutoff(x):
    # C-infinity; plateau 2*pi, compact support 3*pi.
    s=np.clip((np.abs(x)-2*np.pi)/np.pi,0,1)
    a=np.exp(-1/np.maximum(s,1e-300)); b=np.exp(-1/np.maximum(1-s,1e-300))
    return b/(a+b)

def run(modes,n,L,scale,tend,dtmax,workers=2):
    assert n%2==0 and L>6*np.pi and tend>0 and scale!=0
    nu=1.; V=L**3; dx=L/n; ax=np.arange(n)*dx-L/2
    coords=(ax[:,None,None],ax[None,:,None],ax[None,None,:])
    f=np.rint(np.fft.fftfreq(n)*n).astype(int); g=np.rint(np.fft.rfftfreq(n)*n).astype(int)
    ix,iy,iz=f[:,None,None],f[None,:,None],g[None,None,:]
    k=tuple(2*np.pi/L*z for z in (ix,iy,iz)); k2=sum(z*z for z in k)
    inv=np.divide(1.,k2,out=np.zeros_like(k2),where=k2>0)
    mask=(3*np.abs(ix)<n)&(3*np.abs(iy)<n)&(3*np.abs(iz)<n)
    tail=mask & (np.maximum(np.maximum(np.abs(ix),np.abs(iy)),np.abs(iz))>=.25*n)
    weight=np.full(n//2+1,2.); weight[0]=weight[-1]=1.
    boundary=np.maximum(np.maximum(np.abs(coords[0]),np.abs(coords[1])),np.abs(coords[2]))>(3*np.pi+L/2)/2
    def ft(a): return fft.rfftn(a,axes=(-3,-2,-1),norm='forward',workers=workers)
    def it(a): return fft.irfftn(a,s=(n,n,n),axes=(-3,-2,-1),norm='forward',workers=workers)
    def curl(a): return 1j*cross(k,a)
    def project(a):
        z=sum(k[i]*a[i] for i in range(3))*inv
        a=np.stack([a[i]-k[i]*z for i in range(3)])*mask
        a[:,0,0,0]=0
        return a
    chi=cutoff(coords[0])*cutoff(coords[1])*cutoff(coords[2]); A=np.zeros((3,n,n,n))
    for m in modes:
        q=np.array(m['k'],dtype=float); a=np.array(m['amplitude'],dtype=float)
        assert m['wave']=='sin' and q@a==0
        c=np.cross(q,a)/(q@q); phase=sum(q[i]*coords[i] for i in range(3))
        A+=c[:,None,None,None]*np.cos(phase)
    raw=scale*curl(ft(A*chi)); u=project(raw)
    def normhat(a): return np.sum(np.abs(a)**2,axis=0)*weight
    raw_z=float(np.sum(k2*normhat(raw))); z0=float(np.sum(k2*normhat(u)))
    loss=max(0.,1-z0/raw_z)
    def rhs(h):
        v=it(h); w=it(curl(h)); q=project(ft(cross(v,w)))
        p=normhat(h); kw=k2*p
        tr=np.sum((h.conj()*q).real,axis=0)*weight
        K=.5*V*float(p.sum()); Z=.5*V*float(kw.sum()); D=V*float((k2*kw).sum())
        T=V*float((k2*tr).sum()); kt=V*float(tr.sum())
        speed=float(np.sqrt(np.sum(v*v,axis=0)).max()); w2=np.sum(w*w,axis=0)
        div=sum(k[i]*h[i] for i in range(3))
        divrel=float(np.sqrt(np.sum(np.abs(div)**2*weight)/max(kw.sum(),1e-300)))
        d={'K':K,'Z':Z,'stretch':T,'diss':nu*D,'Z_rate':T-nu*D,'K_nonlinear':kt,
           'omega_max':float(np.sqrt(w2.max())),'speed_max':speed,'div_relative':divrel,
           'tail_Z_fraction':float(kw[tail].sum()/max(kw.sum(),1e-300)),
           'boundary_K_fraction':float(np.sum(v[:,boundary]**2)/max(np.sum(v*v),1e-300))}
        return q-nu*k2*h,d
    def stretch_audit(h,d):
        w=it(curl(h)); s=0.
        for j in range(3):
            grad=it(1j*k[j]*h)
            s+=float(np.mean(w[j]*np.sum(w*grad,axis=0)))*V
        error=abs(s-d['stretch'])/max(abs(s),d['diss'],1e-300)
        assert error<1e-9, (s,d['stretch'],error)
        return error
    t=0.; intK=0.; intZ=0.; intS=0.; intD=0.; rows=[]
    a,d=rhs(u); K0=d['K']; Z0=d['Z']; lastK=K0; audit0=stretch_audit(u,d)
    def row(t,d):
        return {'t':t,**d,'integral_stretch':intS,'integral_diss':intD,
                'K_balance_relative':(d['K']-K0-intK)/K0,'Z_balance_relative':(d['Z']-Z0-intZ)/Z0}
    rows.append(row(t,d)); steps=0; maxk2=float(k2[mask].max())
    while t<tend-1e-12:
        dt=min(dtmax,.2*dx/max(d['speed_max'],1e-12),.35/(nu*maxk2),tend-t)
        b,e=rhs(u+.5*dt*a); c,f_=rhs(u+.5*dt*b); g_,h=rhs(u+dt*c)
        ds=(d,e,f_,h)
        def quad(key): return dt*(ds[0][key]+2*ds[1][key]+2*ds[2][key]+ds[3][key])/6
        intK+=quad('K_nonlinear')-2*nu*quad('Z'); intS+=quad('stretch'); intD+=quad('diss'); intZ=intS-intD
        u=project(u+dt*(a+2*b+2*c+g_)/6); t+=dt; steps+=1
        a,d=rhs(u); assert np.isfinite(u).all() and all(np.isfinite(v) for v in d.values())
        assert d['K']<=lastK+1e-10*K0; lastK=d['K']; rows.append(row(t,d))
    audit1=stretch_audit(u,d)
    summary={'n':n,'L_over_pi':L/np.pi,'dx':dx,'scale':scale,'steps':steps,'dtmax':dtmax,
             'initial_Z_truncation_fraction_discrete':loss,'initial_Z_rate':rows[0]['Z_rate'],
             'Z_peak_ratio':max(r['Z'] for r in rows)/Z0,'omega_peak_ratio':max(r['omega_max'] for r in rows)/rows[0]['omega_max'],
             'final_K_ratio':d['K']/K0,'final_Z_ratio':d['Z']/Z0,
             'final_omega_ratio':d['omega_max']/rows[0]['omega_max'],
             'max_div_relative':max(r['div_relative'] for r in rows),
             'max_K_balance_relative':max(abs(r['K_balance_relative']) for r in rows),
             'max_Z_balance_relative':max(abs(r['Z_balance_relative']) for r in rows),
             'max_tail_Z_fraction':max(r['tail_Z_fraction'] for r in rows),
             'max_boundary_K_fraction':max(r['boundary_K_fraction'] for r in rows),
             'max_K_nonlinear_relative':max(abs(r['K_nonlinear']) for r in rows)/K0,
             'stretch_audit_relative':max(audit0,audit1)}
    assert summary['max_div_relative']<1e-10 and summary['max_K_nonlinear_relative']<1e-9
    assert summary['max_K_balance_relative']<1e-3 and summary['max_Z_balance_relative']<1e-3
    return summary,rows

def describe(rows):
    t=np.array([r['t'] for r in rows]); z=np.array([r['Z'] for r in rows]); omega=np.array([r['omega_max'] for r in rows])
    rates=np.array([r['Z_rate'] for r in rows]); ratio=np.array([r['stretch']/r['diss'] for r in rows])
    peak=int(np.argmax(z)); crossings=[]
    for i in range(len(t)-1):
        if rates[i]>0 and rates[i+1]<=0:
            crossings.append({'bracket':[float(t[i]),float(t[i+1])],
              'interpolated_time':float(t[i]+(t[i+1]-t[i])*rates[i]/(rates[i]-rates[i+1])),
              'negative_through_final_sample':bool(np.all(rates[i+1:]<=0))})
    # This is a sample-based diagnostic; no assertion about times between samples.
    return {'initial_stretch_to_dissipation':float(ratio[0]),'final_stretch_to_dissipation':float(ratio[-1]),
            'peak_time_sample':float(t[peak]),'downcrossings':crossings,
            'initial_growth_and_later_decay_sampled':bool(rates[0]>0 and 0<peak<len(t)-1 and z[-1]<z[peak] and crossings),
            'initial_relative_amplitude_threshold_estimate':float(rows[0]['diss']/rows[0]['stretch']) if rows[0]['stretch']>0 else None,
            'integrated_stretch_over_initial_Z':rows[-1]['integral_stretch']/z[0],
            'integrated_diss_over_initial_Z':rows[-1]['integral_diss']/z[0],
            'sampled_integral_omega_max':float(np.sum((omega[1:]+omega[:-1])*.5*np.diff(t))),
            'tend':float(t[-1])}

def case(a):
    raw=a.source.read_bytes(); modes=json.loads(raw)['task']['tasks'][0]['modes']; a.out.mkdir(parents=True,exist_ok=True)
    cfg={'coarse':(96,8,.002),'fine':(144,8,.002),'wide':(144,12,.002),'half_dt':(96,8,.001)}
    n,l,dt=cfg[a.variant]; s,r=run(modes,n,l*np.pi,a.scale,a.tend,dt)
    for row in r:
        row['stretch_to_dissipation']=row['stretch']/row['diss']
    report={'case':f'{a.scale:g}x_{a.variant}','source_sha256':hashlib.sha256(raw).hexdigest(),
       **s,**describe(r),'domain':'periodic-box proxy for R3','global_regularity':'UNKNOWN'}
    with (a.out/'series.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=r[0]); w.writeheader(); w.writerows(r)
    (a.out/'case.json').write_text(json.dumps(report,indent=2)+'\n')
    print('DRNAS_NS_R3_03_CASE '+json.dumps(report),flush=True)

def aggregate(a):
    a.out.mkdir(parents=True,exist_ok=True)
    paths=sorted(a.collect.rglob('case.json'))
    reports={}; series={}
    for path in paths:
        r=json.loads(path.read_text()); name=r['case']
        assert name not in reports
        reports[name]=r
        with path.with_name('series.csv').open() as f:
            series[name]=[{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]
    expected={f'{s}x_{v}' for s in (3,4) for v in ('coarse','fine','wide','half_dt')}
    missing=sorted(expected-set(reports)); findings={}
    keys=('final_K_ratio','final_Z_ratio','final_omega_ratio','Z_peak_ratio','omega_peak_ratio')
    for scale in (3,4):
        def comp(x,y):
            p,q=(reports.get(f'{scale}x_{v}') for v in (x,y))
            if not p or not q:return None
            return {k:abs(p[k]-q[k]) for k in keys}
        checks={'spatial':comp('coarse','fine'),'box_at_matched_dx':comp('coarse','wide'),'time_step':comp('coarse','half_dt')}
        group=[r for k,r in reports.items() if k.startswith(f'{scale}x_')]
        times=[r['downcrossings'][0]['interpolated_time'] for r in group if r['downcrossings']]
        spread=max(times)-min(times) if len(times)==4 else None
        # Numerical criteria selected before data: not rigorous error bounds.
        converged=all(c is not None and all(v<.03 for v in c.values()) for c in checks.values()) and len(group)==4 and all(r['max_tail_Z_fraction']<.01 and r['initial_Z_truncation_fraction_discrete']<.01 for r in group)
        event=bool(len(group)==4 and all(r['initial_growth_and_later_decay_sampled'] for r in group))
        findings[str(scale)]={'comparisons':checks,'crossing_time_spread':spread,
            'numerical_screen':'WITHIN_SELECTED_TOLERANCES' if converged else 'REFINEMENT_REQUIRED',
            'cycle':'REPRODUCED_WITHIN_SELECTED_TOLERANCES' if event and converged and spread is not None and spread<.02 else 'CANDIDATE_ONLY' if event else 'NOT_CONFIRMED'}
    result={'cases':reports,'missing':missing,'findings':findings,'global_regularity':'UNKNOWN',
      'scope':'Finite numerical evolution on periodic boxes. No exact R3 trajectory, certified continuum error, or universal stability proof.'}
    (a.out/'summary.json').write_text(json.dumps(result,indent=2)+'\n')
    print('DRNAS_NS_R3_03 '+json.dumps(result),flush=True)
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig,axes=plt.subplots(2,2,figsize=(12,8),layout='constrained')
    for name,r in series.items():
        t=[v['t'] for v in r]
        for ax,key in zip(axes.flat,('Z','omega_max','K','stretch_to_dissipation')):
            ax.plot(t,[v[key]/r[0][key] if key!='stretch_to_dissipation' else v[key] for v in r],label=name)
    axes[1,1].axhline(1,linewidth=.8,linestyle='--')
    for ax,title in zip(axes.flat,('Enstrophy / initial','Maximum vorticity / initial','Kinetic energy / initial','Stretching / viscous loss')):
        ax.set(title=title,xlabel='Time'); ax.grid(alpha=.2); ax.legend(fontsize=7)
    fig.suptitle('NS-R3-03 | amplified vortex feedback, periodic-box proxy'); fig.savefig(a.out/'feedback.png',dpi=200); plt.close(fig)
    if missing:raise SystemExit('Missing cases: '+str(missing))

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--source',type=Path,default=Path(__file__).with_name('DRNAS_IRS_08_STRAIN.json'))
    p.add_argument('--out',type=Path,required=True); p.add_argument('--scale',type=int,choices=(3,4))
    p.add_argument('--variant',choices=('coarse','fine','wide','half_dt'))
    p.add_argument('--tend',type=float,default=.30); p.add_argument('--collect',type=Path)
    a=p.parse_args()
    if a.collect:aggregate(a)
    else:
        assert a.scale is not None and a.variant is not None
        case(a)
if __name__=='__main__':main()
