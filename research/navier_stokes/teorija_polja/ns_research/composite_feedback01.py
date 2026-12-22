"""Replay signed composite feedback on existing data; no new solver or profile."""
import argparse,csv,json,math,sys
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import active_g_audit as active
import jplus_riccati01 as ric

HERE=Path(__file__).resolve().parent
def emit(path,obj):
    data=json.dumps(obj,allow_nan=False);path.write_text(data+"\n");print("COMPOSITE_FEEDBACK01",data,flush=True)
def read(p):
    with p.open() as f:return [{k:float(v) for k,v in x.items()} for x in csv.DictReader(f)]

def peak(t,x):
    i=int(np.argmax(x));return dict(t=float(t[i]),value=float(x[i]),index=i)
def lag(t,x,y):
    # positive lag means y follows x; fixed resampling and lag window, not causality
    grid=np.linspace(t[0],t[-1],512);a=np.interp(grid,t,x);b=np.interp(grid,t,y)
    def corr(c,d):
        if np.std(c)==0 or np.std(d)==0:return None
        return float(np.corrcoef(c,d)[0,1])
    options=[]
    for i in range(-128,129):
        v=corr(a[:-i],b[i:]) if i>0 else corr(a[-i:],b[:i]) if i<0 else corr(a,b)
        if v is not None and math.isfinite(v):options.append((i,v))
    if not options:return dict(zero=None,lag=None,corr=None)
    k,v=max(options,key=lambda j:abs(j[1]))
    return dict(zero=corr(a,b),lag=float(k*(grid[1]-grid[0])),corr=v)

def positive_clock_j(q,tau):
    j=np.zeros(len(q))
    for i,(a,b) in enumerate(zip(q,q[1:])):
        if max(a,b)<=0:j[i+1]=j[i];continue
        lo=0 if a>=0 else -a/(b-a);hi=1 if b>=0 else -a/(b-a)
        x=a+lo*(b-a);y=a+hi*(b-a)
        j[i+1]=j[i]+(tau[i+1]-tau[i])*(hi-lo)*(x*x+x*y+y*y)/3
    return j

def primary(t,z,b,d,om,e,nu):
    h=b-d;q=h/z**2;tau=(e[0]-e)/(2*nu)
    if np.min(z)<=0 or not np.all(np.diff(t)>0) or not np.all(np.diff(tau)>0):raise ValueError("invalid or unresolved clock")
    J=positive_clock_j(q,tau);peaks={k:peak(t,v) for k,v in [('Z',z),('B',b),('D',d),('omega_max',om)]}
    i=peaks['Z']['index'];o=peaks['omega_max']['index']
    return dict(peaks=peaks,Z_to_omega_delay=float(t[o]-t[i]),omega_at_Zpeak=float(om[i]),J=float(J[-1]),
        J_after_Zpeak=float(J[-1]-J[i]),J_at_Zpeak=float(J[i]),Q_at_Zpeak=float(q[i]),R_at_Zpeak=float(b[i]/d[i]),
        chronological_order=bool(t[i]<=peaks['B']['t']<=peaks['D']['t']<=t[o]),
        K_initial=float(d[0]/(nu*z[0])),K_max=float(max(d/(nu*z))),K_at_Zpeak=float(d[i]/(nu*z[i])),
        post_Zpeak_new_omega_records=int(sum(om[k]>max(om[:k]) for k in range(i+1,len(t)))),
        E_clock_trapezoid_error=float(max(abs(tau-np.r_[0,np.cumsum(np.diff(t)*(z[:-1]+z[1:])/2)]))))

def exact(out):
    sys.path.insert(0,str(HERE/'engine'))
    import exact as x
    values=[]
    for d in (F(0),F(1,2),F(1),F(2),F(4)):
        base=x.family(d);coeff=x.coefficients(d);nu=coeff['P']/coeff['X']
        for a in (F(999,1000),F(1),F(1001,1000),F(2)):
            u={k:x.scale(a,v) for k,v in base.items()};nl=x.bilinear(u,u);lap=x.lap(u)
            z=x.ip(u,u)/2; b=x.ip(u,nl); p=x.ip(u,u,2);m2=x.ip(u,u,3)
            ppnl=2*x.ip(u,nl,2);ppv=-2*nu*m2;pp=ppnl+ppv
            H=b-nu*p;K=p/z;Q=H/z**2;R=b/(nu*p)
            # K variance identity; independent algebraic forms
            kn=ppnl/z-K*b/z;kv=ppv/z+nu*K*K
            variance=m2/(2*z)-(p/(2*z))**2
            assert variance>=0 and kv==-4*nu*variance<=0
            assert kn+kv==pp/z-K*H/z
            scaled={k:v*a**({'E':2,'Z':2,'P':3,'X':2,'A':4,'B':3,'C':2}[k]) for k,v in coeff.items()}
            row=x.evaluate(scaled,nu);Hp=row['Ydot'];Bp=Hp+nu*pp;Gp=Hp/z**3
            Rp=(Bp-nu*R*pp)/(nu*p)
            assert Rp==(Bp*p-b*pp)/(nu*p*p)
            L=nu*p/z**2;Ltau=nu*pp/z**3-2*Q*L
            Qtau=Gp-2*Q*Q
            assert Qtau==(Hp*z-2*H*H)/z**4
            vals={}
            for alpha in (F(0),F(1),F(4)):
                # L0 chosen equal to initial L for each exact test. On Q=0
                # positive right derivative when Qtau>0, not derivative on negative side.
                dq=Qtau if Q>0 or (Q==0 and Qtau>0) else F(0)
                Vdot=dq-alpha*Ltau/4
                vals[str(alpha)]=str(Vdot+F(1,2)*max(Q,F(0))**2)
            values.append(dict(d=str(d),nu=str(nu),amplitude=str(a),Z=str(z),H=str(H),K=str(K),Q=str(Q),R=str(R),Kdot_nl=str(kn),Kdot_visc=str(kv),
               spectral_variance=str(variance),Q_tau=str(Qtau),R_t=str(Rp),feedback_residual=vals))
    emit(out/'exact.json',dict(scope="EXACT_INITIAL_JETS",rows=values,claim="K'_visc=-4nu Var_{omega}(k²)<=0; increases of K come from nonlinear term. Signed composite storage not a theorem."))

def replay(out,folder,geometry,source_scope):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    rows=read(folder/'history.csv');spec=json.loads((folder/'spec.json').read_text())
    nu=float(F(spec['nu']));scales=[json.loads(l) for l in (folder/'scale_stream.jsonl').read_text().splitlines()]
    assert len(rows)==len(scales)==len(geometry)==spec['steps']+1
    A=lambda k:np.array([r[k] for r in rows],float)
    t,z,b,d,bp,dp,om,e,tau=(A(k) for k in ('t','Z','P','D','Pdot','Ddot','omega_max','E','tau'))
    h=b-d;Q=h/z**2;G=(bp-dp)/z**3;K=d/(nu*z);R=b/d;L=d/z**2
    Kn=A('Ddot_nl')/(nu*z)-K*b/z
    Kv=A('Ddot_visc')/(nu*z)+nu*K*K
    Kdot=dp/(nu*z)-K*h/z
    Rdot=(bp-R*dp)/d
    Ltau=dp/z**3-2*Q*L
    Q_tau=G-2*Q**2
    assert np.max(abs(Kdot-Kn-Kv)/(1+abs(Kdot)))<1e-8
    assert np.max(Kv/(1+abs(Kdot)))<1e-8
    J=positive_clock_j(Q,tau);old,_=ric.riccati(rows,nu)
    assert abs(J[-1]-old['J_plus'])<1e-8*(1+J[-1])
    shape,direction=geometry.T
    tail=np.array([r['tail_Z'] for r in scales]);warn=np.array([r['warning'] for r in scales])
    # Existing detailed CAPTURE split: no double counting of aggregates.
    comp={k:2*A(k) for k in active.DETAILED_U_KEYS}
    comp['P_projection_residual']=bp/z**3-sum(comp.values())
    for k in active.D_KEYS:comp[k]=-A(k)/z**3
    comp['D_split_residual']=-dp/z**3-sum(comp[k] for k in active.D_KEYS)
    assert np.max(abs(sum(comp.values())-G)/(1+abs(G)))<1e-8
    stats=primary(t,z,b,d,om,e,nu)
    # Whole phases include negative-H intervals, unlike active-only Riccati audit.
    bounds=sorted(set([0,len(t)-1,*[v['index'] for v in stats['peaks'].values()]]))
    phase=[]
    for lo,hi in zip(bounds,bounds[1:]):
        if lo==hi:continue
        sl=slice(lo,hi+1);ss=tau[sl]
        parts={k:float(np.trapezoid(v[sl],ss)) for k,v in comp.items()}
        phase.append(dict(t0=float(t[lo]),t1=float(t[hi]),delta_J=float(J[hi]-J[lo]),delta_Q=float(Q[hi]-Q[lo]),
            signed_G=float(np.trapezoid(G[sl],ss)),components=parts,
            delta_K=float(K[hi]-K[lo]),K_nl=float(np.trapezoid(Kn[sl],t[sl])),
            K_visc=float(np.trapezoid(Kv[sl],t[sl])),
            K_budget_residual=float(abs(K[hi]-K[lo]-np.trapezoid(Kdot[sl],t[sl]))),
            K_shape_change=float(shape[hi]-shape[lo]),directional_share_mean=float(np.mean(direction[sl])),
            shell_PiZ={k:float(np.trapezoid([scales[i]['bands'][k]['PiZ'] for i in range(lo,hi+1)],t[sl])) for k in scales[0]['bands']},
            tail_max=float(max(tail[sl]))))
    # Storage uses initial L0; never optimize constants to these observations.
    L0=float(L[0]);eps=.5;storage=[]
    for alpha in (0.,1.,4.):
        V=np.maximum(Q,0)+alpha*L0**2/(L0+L)
        debit=V-V[0]+eps*J
        res=np.where(Q>0,G-(2-eps)*Q**2,0.)-alpha*(L0/(L0+L))**2*Ltau
        storage.append(dict(alpha=alpha,V0=float(V[0]),V_min=float(min(V)),V_max=float(max(V)),
            max_sampled_residual=float(max(res)),max_sampled_prefix=float(max(debit)),
            terminal_debit=float(debit[-1]),positive_residual_samples=int(sum(res>0))))
    lags={name:lag(t,x,y) for name,x,y in [('B_to_D',b,d),('B_to_K',b,K),('Z_to_omega',z,om),
        ('K_nonlinear_to_D',Kn,d),('pressure_aniso_to_Q',comp['U_pressure_aniso'],Q),('flatness_to_K',shape,K)]}
    with (out/'composite-trace.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['t','tau','Z','B','nuP','H','K','R','Q','G','Kdot_nl','Kdot_visc','Rdot','Q_tau','L','Ltau','J_plus','flatness','directional_share','tail']+list(comp))
        w.writerows(zip(t,tau,z,b,d,h,K,R,Q,G,Kn,Kv,Rdot,Q_tau,L,Ltau,J,shape,direction,tail,*comp.values()))
    with (out/'phase-components.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['t0','t1','component','signed_G_integral'])
        for p in phase:
            for k,v in p['components'].items():w.writerow([p['t0'],p['t1'],k,v])
    fig,ax=plt.subplots(4,1,figsize=(10,11),sharex=True)
    for k,v in [('Z',z),('B',b),('D',d),('omega max',om)]:ax[0].plot(t,v/max(abs(v)),label=k)
    ax[0].legend();ax[1].plot(t,K,label='K');ax[1].plot(t,shape,label='flatness');ax[1].legend()
    ax[2].plot(t,Kn,label="K'_nl");ax[2].plot(t,Kv,label="K'_visc");ax[2].axhline(0,color='k');ax[2].legend()
    ax[3].plot(t,Q,label='Q');a2=ax[3].twinx();a2.plot(t,J,color='orange',label='J+');ax[3].legend();a2.legend(loc='lower right')
    for axis in ax:
        for v in stats['peaks'].values():axis.axvline(v['t'],color='grey',lw=.6,alpha=.5)
    fig.tight_layout();fig.savefig(out/'feedback.png',dpi=150);plt.close(fig)
    fig,ax=plt.subplots(figsize=(11,4))
    k=list(comp);xs=np.arange(len(k));ax.bar(xs,[old['signed_components'][s] for s in k]);ax.axhline(0,color='k');ax.set_xticks(xs,k,rotation=70,ha='right',fontsize=7)
    ax.set_ylabel('active signed G*');fig.tight_layout();fig.savefig(out/'active-budget.png',dpi=150);plt.close(fig)
    emit(out/'summary.json',dict(scope="SAMPLED_REPLAY_ONLY",source_scope=source_scope,spec=spec,primary=stats,
        max_tail=float(max(tail)),warnings=int(sum(warn)),K_visc_max=float(max(Kv)),K_nl_peak=peak(t,Kn),K_max=peak(t,K),
        terminal_K=float(K[-1]),phases=phase,lags=lags,storage_screen=storage,eps=eps,
        full_active_signed_components=old['signed_components'],episodes=old['episodes'],identity_residual=old['identity_residual'],
        conclusion="Correlation and normalized storage screen are not causation or uniform bounds."))

def mobile(out,path,columns,nu):
    # Explicit column mapping is required; never infer determinant proxy as production.
    import hashlib
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    required=list(columns.values())+['Pdot_mac','Ddot','Ydot','G_tau','J_plus','tau_energy','N','scene','nu','dt_divisor','perturbation','seed_id','omega_flatness','angular_alignment','D_mag','D_dir','resolution_flag','high_Z_fraction','spectrum_age','stretch2','pressure_iso','pressure_aniso','visc_omega','visc_strain','R_mac','R_center']
    required=list(dict.fromkeys(required))
    values={k:[] for k in required}
    with path.open() as f:
        rdr=csv.DictReader(f)
        for k in required:
            if k not in rdr.fieldnames:raise ValueError(f'missing mobile column {k}')
        for row in rdr:
            for k in required:values[k].append(float(row[k]))
    v={k:np.array(x) for k,x in values.items()}
    for k in ('N','scene','nu','dt_divisor','perturbation','seed_id'):assert np.all(v[k]==v[k][0])
    assert abs(v['nu'][0]-nu)<1e-12
    t,z,b,d,om,e=[v[columns[k]] for k in ('t','Z','B','D','omega','E')]
    stats=primary(t,z,b,d,om,e,nu);tau=(e[0]-e)/(2*nu);h=b-d;Q=h/z**2
    J=positive_clock_j(Q,tau);G=(v['Pdot_mac']-v['Ddot'])/z**3
    K=d/(nu*z);R=b/d;Kdot=v['Ddot']/(nu*z)-K*h/z
    L=d/z**2;Ltau=v['Ddot']/z**3-2*Q*L
    # App pressure/deformation diagnostics use a separate reconstruction.
    # Retain exact arithmetic residual against actual MAC derivative; never
    # identify it with the app's independently defined R_mac or R_center.
    components={k:v[k]/z**3 for k in ('stretch2','pressure_iso','pressure_aniso','visc_omega','visc_strain')}
    components['minus_Ddot']=-v['Ddot']/z**3
    components['MAC_trace_residual']=G-sum(components.values())
    assert np.max(abs(sum(components.values())-G)/(1+abs(G)))<1e-8
    split_d=d-v['D_mag']-v['D_dir']
    shapes=v['omega_flatness'];share=v['D_dir']/d;tail=v['high_Z_fraction']
    bounds=sorted(set([0,len(t)-1,*[x['index'] for x in stats['peaks'].values()]]))
    phases=[]
    for lo,hi in zip(bounds,bounds[1:]):
        if hi<=lo:continue
        s=slice(lo,hi+1)
        phases.append(dict(t0=float(t[lo]),t1=float(t[hi]),delta_J=float(J[hi]-J[lo]),delta_Q=float(Q[hi]-Q[lo]),
            signed_components={k:float(np.trapezoid(x[s],tau[s])) for k,x in components.items()},
            delta_K=float(K[hi]-K[lo]),Kdot_integral=float(np.trapezoid(Kdot[s],t[s])),
            direction_share_mean=float(np.mean(share[s])),flatness_change=float(shapes[hi]-shapes[lo])))
    storage=[];L0=float(L[0])
    for alpha in (0.,1.,4.):
        V=np.maximum(Q,0)+alpha*L0**2/(L0+L)
        res=np.where(Q>0,G-1.5*Q**2,0.)-alpha*(L0/(L0+L))**2*Ltau
        storage.append(dict(alpha=alpha,max_sampled_prefix=float(max(V-V[0]+.5*J)),max_sampled_residual=float(max(res))))
    lags={name:lag(t,x,y) for name,x,y in [('B_to_D',b,d),('B_to_K',b,K),('Z_to_omega',z,om),
            ('flatness_to_K',shapes,K),('pressure_aniso_to_Q',components['pressure_aniso'],Q)]}
    with (out/'mobile-trace.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['t','Z','B_mac','D_solver','Q','K','R','G_direct','Kdot','J_recomputed','J_export','omega_max','flatness','direction_share','D_split_residual','high_Z_fraction']+list(components))
        w.writerows(zip(t,z,b,d,Q,K,R,G,Kdot,J,v['J_plus'],om,shapes,share,split_d,tail,*components.values()))
    fig,ax=plt.subplots(3,1,figsize=(10,9),sharex=True)
    for k,x in [('Z',z),('B',b),('D',d),('omega',om)]:ax[0].plot(t,x/max(abs(x)),label=k)
    ax[0].legend();ax[1].plot(t,Q,label='Q');a2=ax[1].twinx();a2.plot(t,J,color='orange',label='J+');ax[1].legend();a2.legend(loc='lower right')
    ax[2].plot(t,K,label='K');ax[2].plot(t,shapes,label='flatness');ax[2].legend()
    for axis in ax:
        for x in stats['peaks'].values():axis.axvline(x['t'],color='grey',alpha=.5,lw=.6)
    fig.tight_layout();fig.savefig(out/'mobile-feedback.png',dpi=150);plt.close(fig)
    params={k:float(v[k][0]) for k in ('N','scene','nu','dt_divisor','perturbation','seed_id')}
    emit(out/'mobile-summary.json',dict(scope="USER_MOBILE_SAMPLED_PRIMARY_AND_DIAGNOSTIC_BUDGET",params=params,columns=columns,
        source_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),samples=len(t),T=float(t[-1]),primary=stats,J_export=float(v['J_plus'][-1]),
        J_export_discrepancy=float(abs(J[-1]-v['J_plus'][-1])),max_clock_discrepancy=float(max(abs(tau-v['tau_energy']))),
        max_direct_G_difference_from_export=float(max(abs(G-2*v['G_tau']))),
        max_D_split_relative_residual=float(max(abs(split_d)/d)),max_tail=float(max(tail)),resolution_flag_samples=int(sum(v['resolution_flag']!=0)),
        spectrum_max_age=float(max(v['spectrum_age'])),K_max=peak(t,K),K_end=float(K[-1]),phases=phases,lags=lags,storage_screen=storage,
        limitations="Mobile finite-difference diagnostics; no exact projected derivative or continuum error certificate, no spectral flux inferred from occupancy. D_mag+D_dir need not match solver D; keep residual. No independent Kdot_NL/visc split without Ddot partition."))

def paired_mobile(out,dirs):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    summaries=[json.loads((d/'mobile-summary.json').read_text()) for d in dirs]
    traces=[read(d/'mobile-trace.csv') for d in dirs]
    for k in ('scene','nu','dt_divisor','perturbation','seed_id'):
        assert summaries[0]['params'][k]==summaries[1]['params'][k]
    assert [s['params']['N'] for s in summaries]==[48.,96.]
    shared=min(s['T'] for s in summaries)
    summary=[]
    fig,ax=plt.subplots(4,1,figsize=(10,10),sharex=True)
    for n,s,r in zip((48,96),summaries,traces):
        arr=lambda k:np.array([x[k] for x in r],float)
        t=arr('t');m=t<=shared;J=float(np.interp(shared,t,arr('J_recomputed')))
        p=s['primary'];a,b=p['peaks']['Z']['t'],p['peaks']['omega_max']['t']
        phases=[x for x in s['phases'] if x['t0']>=a and x['t1']<=b]
        terms={k:sum(x['signed_components'][k] for x in phases) for k in phases[0]['signed_components']}
        summary.append(dict(N=n,J_common=J,peak_times={k:x['t'] for k,x in p['peaks'].items()},
            J_after_Zpeak=float(J-p['J_at_Zpeak']),omega_relative_rise=p['peaks']['omega_max']['value']/p['omega_at_Zpeak']-1,
            K_at_Zpeak=p['K_at_Zpeak'],K_max=s['K_max']['value'],K_max_t=s['K_max']['t'],
            signed_G_after_Z_before_omega=sum(terms.values()),signed_terms=terms,
            MAC_residual=terms['MAC_trace_residual'],K_change_after_Z_before_omega=sum(x['delta_K'] for x in phases),
            D_split_relative_residual=s['max_D_split_relative_residual']))
        for axis,key in zip(ax,('Z','omega_max','K','J_recomputed')):axis.plot(t[m],arr(key)[m],label=str(n)+'³');axis.set_ylabel(key);axis.legend()
    ax[-1].set_xlabel('t');fig.tight_layout();fig.savefig(out/'mobile-paired.png',dpi=150);plt.close(fig)
    rel=100*(summary[1]['J_common']/summary[0]['J_common']-1)
    emit(out/'mobile-pair.json',dict(scope="MATCHED_MOBILE_METADATA_SAMPLED_ONLY",T_common=shared,cases=summary,J_relative_change_percent=rel,
        note="Same reported scene and perturbation, seed verified separately at input. Not a continuum bound; adaptive CFL divisors do not establish matched physical timestep. Signed trace residual retained."))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=Path);p.add_argument('--previous',type=Path);p.add_argument('--exact',action='store_true');p.add_argument('--mobile',type=Path);p.add_argument('--columns-json');p.add_argument('--nu',type=float);p.add_argument('--pair',nargs=2,type=Path)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    if a.exact:exact(a.out)
    elif a.pair:paired_mobile(a.out,a.pair)
    elif a.mobile:mobile(a.out,a.mobile,json.loads(a.columns_json),a.nu)
    else:
        folder=a.previous/'trajectory'
        if (a.previous/'geometry.csv').exists():
            geo=np.genfromtxt(a.previous/'geometry.csv',delimiter=',',names=True)
            geom=np.column_stack((geo['K'],geo['directional_D_share']))
        else:
            geo=np.genfromtxt(a.previous/'entry-trace.csv',delimiter=',',names=True,usecols=(8,9),dtype=float)
            geom=np.column_stack((geo['K'],geo['directional_dissipation_share']))
        replay(a.out,folder,geom,'GitHub existing CAPTURE artifact; not mobile TG pair')
