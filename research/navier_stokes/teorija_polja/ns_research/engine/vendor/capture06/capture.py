import argparse, csv, json
from pathlib import Path
import numpy as np

def record_cost(rows, factor):
    # First sampled upward crossings; log-Z interpolation. Disjoint windows.
    keys=('t','tau','E','Z','H','J','W','U','U_stretch','U_transport','U_deform','U_pressure','U_visc')
    def node(a,b,f):
        v={k:float(a[k]+f*(b[k]-a[k])) for k in keys}
        v['Z']=float(np.exp(np.log(a['Z'])+f*(np.log(b['Z'])-np.log(a['Z']))))
        return v
    def integrate(p,q,ledger):
        d=q['tau']-p['tau']
        if d < -1e-10: raise AssertionError('energy clock reversed')
        fun={'H_signed':lambda r:r['H'],'H_positive':lambda r:max(r['H'],0),
             'cost':lambda r:4*max(r['H'],0)*max(r['J'],0),
             'H_square_cost':lambda r:4*max(r['H'],0)**2,
             'signed_damping':lambda r:4*r['H']*r['J'],
             'U_positive':lambda r:max(r['U'],0)}
        for name in ('U','U_stretch','U_transport','U_deform','U_pressure','U_visc'):
            fun[name]=lambda r,k=name:r[k]
        for name,fn in fun.items(): ledger[name]=ledger.get(name,0.)+d*(fn(p)+fn(q))/2
    first={k:float(rows[0][k]) for k in keys}
    start=first; target=first['Z']*factor; ledger={}; result=[]
    for a,b in zip(rows,rows[1:]):
        p=node(a,b,0.)
        while b['Z']>=target and b['Z']>a['Z'] and a['Z']<target:
            f=float(np.clip(np.log(target/a['Z'])/np.log(b['Z']/a['Z']),0.,1.))
            q=node(a,b,f); q['Z']=target
            integrate(p,q,ledger)
            span=q['tau']-start['tau']; expected=np.log(factor)/2
            e=dict(index=len(result),factor=factor,t_start=start['t'],t_end=q['t'],Z_start=start['Z'],Z_end=target,
                   delta_tau=span,energy_loss=start['E']-q['E'],
                   J_start=start['J'],J_end=q['J'],**ledger)
            e.update(log_ledger_error=abs(e['H_signed']-expected),
                     cs_slack=span*e['cost']-np.log(factor)**2,
                     cs_H2_slack=span*e['H_square_cost']-np.log(factor)**2,
                     inverse_cost=1/e['cost'] if e['cost']>0 else None,
                     J_ledger_error=abs(e['J_end']-e['J_start']-e['U']+e['signed_damping']),
                     U_split_error=abs(e['U']-sum(e[k] for k in ('U_stretch','U_transport','U_deform','U_pressure','U_visc'))))
            result.append(e); start=q; p=q; target*=factor; ledger={}
        integrate(p,node(a,b,1.),ledger)
    return dict(factor=factor,record_count=len(result),records=result,
                inverse_cost_sum=sum(e['inverse_cost'] for e in result if e['inverse_cost'] is not None),
                spent_tau=sum(e['delta_tau'] for e in result),
                partial_next=dict(Z_target=target,**ledger),
                status='SAMPLED_WINDOWS_NOT_CERTIFIED')

def run(n,nu,case,dt,T,out,seed=17,amplitude=1.,observer=None,witness_d=1.,rn_observer=None):
    k=np.array(np.meshgrid(*[np.rint(np.fft.fftfreq(n,1/n))]*3,indexing='ij')); q=(k*k).sum(0); safe=np.where(q,q,1); mask=np.max(abs(k),axis=0)<n/3
    fft=lambda a: np.fft.fftn(a,axes=(-3,-2,-1),norm='forward')
    inv=lambda a: np.fft.ifftn(a,axes=(-3,-2,-1),norm='forward').real
    cross=lambda a,b: np.cross(a,b,axisa=0,axisb=0,axisc=0)
    curl=lambda a: 1j*cross(k,a)
    proj=lambda a: (a-k*(k*a).sum(0)/safe)*mask
    grad=lambda a: inv(1j*a[:,None]*k[None])
    dot=lambda a,b: float(np.mean((a*b).sum(0)))
    def nl(a): return proj(fft(cross(inv(a),inv(curl(a)))))
    def rhs(a): return nl(a)-nu*q*a
    x,y,z=np.meshgrid(*[2*np.pi*np.arange(n)/n]*3,indexing='ij')
    if case=='tg': v=np.array([np.sin(x)*np.cos(y)*np.cos(z),-np.cos(x)*np.sin(y)*np.cos(z),0*z])
    elif case=='jet': v=np.array([np.sin(y),witness_d*np.sin(z),np.sin(x)-np.cos(x)*np.sin(y)])
    elif case=='recovery':
        if not 2<=seed<n/3: raise ValueError('recovery requires 2 <= seed < n/3')
        v=np.array([np.sin(y),0*y,np.sin(x)-np.cos(x)*np.sin(y)+seed**(-2.5)*np.sin(seed*y)])
    elif case=='shear': v=np.array([np.sin(y)+.5*np.sin(3*y),0*y,0*y])
    elif case=='mixed': v=np.array([np.sin(z)+np.cos(y)+.8*np.sin(3*y)*np.cos(2*z),np.sin(x)+np.cos(z)+.8*np.sin(3*z)*np.cos(2*x),np.sin(y)+np.cos(x)+.8*np.sin(3*x)*np.cos(2*y)])
    elif case=='beltrami': v=np.array([np.sin(z)+np.cos(y),np.sin(x)+np.cos(z),np.sin(y)+np.cos(x)])
    else:
        rng=np.random.default_rng(seed); v=np.zeros((3,n,n,n))
        for _ in range(32):
            m=rng.integers(-3,4,3); phase=rng.uniform(0,2*np.pi); amp=rng.normal(size=3)
            if np.any(m): v+=amp[:,None,None,None]*np.cos(m[0]*x+m[1]*y+m[2]*z+phase)
    a=proj(fft(v)); a[:,0,0,0]=0
    if case not in ('jet','recovery'): a/=np.sqrt(np.sum(abs(a)**2))
    if case not in ('recovery','shear','beltrami'): a*=amplitude
    elif amplitude!=1.: raise ValueError('control amplitude must equal 1')
    rows=[]; F=positive=bkm=0.; steps=round(T/dt); dt=T/steps
    for i in range(steps+1):
        wh=curl(a); w=inv(wh); g=grad(a); S=(g+g.swapaxes(0,1))/2; sw=np.einsum('ij...,j...->i...',S,w)
        E=float(np.sum(abs(a)**2)/2); Z=float(np.sum(abs(wh)**2)/2); P=dot(w,sw); D=float(nu*np.sum(q*abs(wh)**2)); C=(P-D)/(2*Z)
        N=nl(a); R=N-nu*q*a; wd=inv(curl(R)); gd=grad(R); sd=(gd+gd.swapaxes(0,1))/2
        Pd=2*dot(wd,sw)+dot(w,np.einsum('ij...,j...->i...',sd,w))
        ph=fft(np.einsum('ij...,ji...->...',g,g))/safe; ph[0,0,0]=0; hp=inv(-k[:,None]*k[None]*ph)
        pressure=-dot(w,np.einsum('ij...,j...->i...',hp,w)); stretch2=dot(sw,sw)
        # Reuse the same Laplacian and signed viscosity terms in both budgets.
        lapw=inv(-q*wh)
        visc_w=2*nu*dot(lapw,sw)
        lapS=inv(-q*fft(S))
        visc_S=nu*dot(w,np.einsum('ij...,j...->i...',lapS,w))
        if rn_observer is None: del lapS
        visc=visc_w+visc_S
        wg=grad(wh); r=np.sqrt((w*w).sum(0)); dr=np.einsum('i...,ij...->j...',w,wg)/np.maximum(r,1e-14)
        geom=nu*float(np.mean(np.maximum(0,(wg*wg).sum((0,1))-(dr*dr).sum(0))))
        # Galerkin Pdot split: retain the same 2/3 mask in every quadratic product.
        # The strain transport is obtained by the product rule from grad(-u.grad u).
        # Unlike the old unprojected quartic formula this compares like with like.
        u=inv(a)
        advh=-fft(np.einsum('j...,ij...->i...',u,g))*mask
        p_ret=ph*mask
        pressh=-1j*k*p_ret
        adv_res=float(np.max(abs(N-advh-pressh)))
        wstr=inv(fft(sw)*mask)
        wtr=inv(-fft(np.einsum('j...,ij...->i...',u,wg))*mask)
        w_res=float(np.max(abs(wstr+wtr-inv(curl(N)))))
        gad=grad(advh); sad=(gad+gad.swapaxes(0,1))/2
        gg=np.einsum('il...,lj...->ij...',g,g)
        sd_def=inv(-fft((gg+gg.swapaxes(0,1))/2)*mask)
        sd_tr=sad-sd_def
        sd_pr=inv(k[:,None]*k[None]*p_ret)
        p_str=2*dot(wstr,sw)
        p_tr=2*dot(wtr,sw)+dot(w,np.einsum('ij...,j...->i...',sd_tr,w))
        p_def=dot(w,np.einsum('ij...,j...->i...',sd_def,w))
        # sd_pr = - Hess(p) on the retained Galerkin band.
        # Keep trace/deviatoric contributions and the full-vs-projected trace gap.
        prw=np.einsum('ij...,j...->i...',sd_pr,w)
        p_pr=dot(w,prw)
        w2=(w*w).sum(0)
        trace_pr=sd_pr[0,0]+sd_pr[1,1]+sd_pr[2,2]
        p_iso=float(np.mean(w2*trace_pr))/3
        p_aniso=dot(w,prw-w*(trace_pr/3))
        p_iso_strain=float(np.mean(w2*(S*S).sum((0,1))))/3
        p_iso_vort=-float(np.mean(w2*w2))/6
        p_iso_projection=p_iso-p_iso_strain-p_iso_vort
        # Exact continuum alignment identity (sampled quadrature here).
        alignment=P*P/(2*Z)
        fluct=sw-(P/(2*Z))*w
        alignment_var=dot(fluct,fluct)
        alignment_res=stretch2-alignment-alignment_var
        deform_projection=p_str+p_def-stretch2
        p_proj_res=Pd-p_str-p_tr-p_def-p_pr-visc
        # CAPTURE02: directional derivatives along the very same Galerkin RHS.
        wN=curl(N); wR=curl(R)
        Dd_nl=float(2*nu*np.real(np.sum(q*np.conj(wh)*wN)))
        Dd_visc=float(-2*nu**2*np.sum(q*q*abs(wh)**2))
        Dd=float(2*nu*np.real(np.sum(q*np.conj(wh)*wR)))
        Dd_stretch=-visc_w
        Dd_transport=-2*nu*float(np.mean(np.einsum('ij...,lj...,il...->...',wg,g,wg,optimize=True)))
        Q=D/(2*nu*Z)
        variance=float(np.sum((q-Q)**2*abs(wh)**2)/(2*Z))
        Q_nl=(Dd_nl-2*nu*Q*P)/(2*nu*Z)
        Q_visc=-2*nu*variance
        Qdot=Dd/(2*nu*Z)-2*C*Q
        L=P/(2*Z)
        Ldot=Pd/(2*Z)-2*C*L
        B=Dd-Pd
        H=C/Z
        G=-B/(2*Z**3)
        Htau=G-4*H*H
        Hdot=Z*Htau
        tau=((rows[0]['E'] if rows else E)-E)/(2*nu)
        Hdot_direct=(Pd-Dd)/(2*Z**2)-2*(P-D)**2/(2*Z**3)
        A=-B/(2*Z)-2*C*C
        ratio=P/D
        ratio_dot=(Pd-ratio*Dd)/D
        om=float(r.max()); mass=(abs(a)**2).sum(0); work=np.real((np.conj(a)*N).sum(0))
        if rows:
            prev=rows[-1]; F+=dt*(prev['C']+C)/2; positive+=dt*(max(prev['C'],0)+max(C,0))/2; bkm+=dt*(prev['omega_max']+om)/2
        row=dict(t=i*dt,E=E,Z=Z,P=P,D=D,C=C,Pdot=Pd,pressure=pressure,stretch2=stretch2,visc_Pdot=visc,geom_D=geom,omega_max=om,F=F,F_positive=positive,BKM_sample_integral=bkm,F_log=float(.5*np.log(Z/(rows[0]['Z'] if rows else Z))),div=float(np.max(abs((k*a).sum(0)))),E_error=float(abs(np.real(np.conj(a)*R).sum()+2*nu*Z)),Z_error=float(abs(np.real(np.conj(wh)*curl(R)).sum()-(P-D))),Pdot_residual=Pd-stretch2-pressure-visc)
        row.update(Ddot=Dd,Ddot_nl=Dd_nl,Ddot_visc=Dd_visc,Ddot_stretch=Dd_stretch,Ddot_transport=Dd_transport,
                   B=B,A=A,P_over_D=ratio,ratio_dot=ratio_dot,k_eff2=D/(2*nu*Z),
                   Ddot_split_error=abs(Dd-Dd_nl-Dd_visc),
                   Ddot_physical_error=abs(Dd_nl-Dd_stretch-Dd_transport))
        row.update(Q=Q,Qdot=Qdot,Q_nl=Q_nl,Q_visc=Q_visc,Q_variance=variance,L=L,Ldot=Ldot,
                   Q_split_error=abs(Qdot-Q_nl-Q_visc),A_split_error=abs(A-Ldot+nu*Qdot),
                   B_normalized=B/(2*Z),B_over_Z2=B/(2*Z)**2)
        row.update(H=H,G=G,Htau=Htau,Hdot=Hdot,tau=tau,
                   H_identity_error=abs(Hdot-Hdot_direct),
                   H_barrier_ratio=G/(4*H*H) if H>1e-8 else 0.,
                   H_drive_positive=max(G,0.),
                   H_damping=4*H*H)
        J=P/(2*Z**2); W=D/(2*Z**2)
        U=Pd/(2*Z**3); V=Dd/(2*Z**3)
        Jtau=U-4*H*J; Wtau=V-4*H*W
        recovery=-Dd_visc/(2*Z**3)
        row.update(J=J,W=W,U=U,V=V,Jtau=Jtau,Wtau=Wtau,Jdot=Z*Jtau,Wdot=Z*Wtau,
                   visc_recovery=recovery,nonrecovery_G=G-recovery,
                   JW_error=abs(H-J+W),JW_derivative_error=abs(Htau-Jtau+Wtau))
        row.update(U_stretch=p_str/(2*Z**3),U_transport=p_tr/(2*Z**3),U_deform=p_def/(2*Z**3),
                   U_pressure=p_pr/(2*Z**3),U_visc=visc/(2*Z**3),
                   projected_Pdot_residual=p_proj_res,projected_adv_residual=adv_res,projected_vorticity_residual=w_res)
        den=2*Z**3
        row.update(U_alignment=alignment/den,U_alignment_variance=alignment_var/den,
                   U_alignment_residual=alignment_res/den,U_deform_projection=deform_projection/den,
                   U_pressure_iso_strain=p_iso_strain/den,U_pressure_iso_vorticity=p_iso_vort/den,
                   U_pressure_iso_projection=p_iso_projection/den,U_pressure_aniso=p_aniso/den,
                   U_pressure_split_residual=(p_pr-p_iso-p_aniso)/den,
                   U_pressure_iso=p_iso/den,U_visc_w=visc_w/den,U_visc_S=visc_S/den)
        for lo,hi in [(0,2),(2,4),(4,8),(8,np.inf)]:
            m=(q>=lo**2)&(q<hi**2); row.update({f'E{lo}':float(mass[m].sum()/2),f'J{lo}':float(work[m].sum()),f'D{lo}':float(nu*(q*mass)[m].sum())})
            row[f'Ddot{lo}']=float(2*nu*np.real(np.sum((q*np.conj(wh)*wR)[:,m])))
        row['Ddot_shell_error']=abs(Dd-sum(row[f'Ddot{lo}'] for lo in (0,2,4,8)))
        if observer is not None:
            observer(row, a, u, w, sw, lapw, k, mask, q, dt, nu)
        if rn_observer is not None:
            rn_observer(row, S, sd_pr, lapS, w, sw, lapw, fluct, nu, u, wd, sd, k)
            del lapS
        rows.append(row)
        if i<steps:
            b=rhs(a+dt*R/2); c=rhs(a+dt*b/2); d=rhs(a+dt*c); a=proj(a+dt*(R+2*b+2*c+d)/6)
    s=dict(case=case,n=n,nu=nu,dt=dt,T=T,seed=seed,E0=rows[0]['E'],E_end=rows[-1]['E'],Z0=rows[0]['Z'],Z_end=rows[-1]['Z'],Z_max=max(r['Z'] for r in rows),C_min=min(r['C'] for r in rows),C_max=max(r['C'] for r in rows),F=F,F_positive=positive,BKM_sample_integral=bkm,F_error=max(abs(r['F']-r['F_log']) for r in rows),C_turns=[r['t'] for p,r in zip(rows,rows[1:]) if p['C']>0>=r['C']],Pdot_turns=[r['t'] for p,r in zip(rows,rows[1:]) if p['Pdot']>0>=r['Pdot']],status='RESEARCH_ONLY')
    for key in ['div','E_error','Z_error','Pdot_residual']: s[key]=max(abs(r[key]) for r in rows)
    # Linear interpolation of crossings; report observed precedence, not forecasts.
    events=[]
    for j,(p,r) in enumerate(zip(rows,rows[1:]),1):
        if p['C']>0>=r['C']:
            alpha=p['C']/(p['C']-r['C'])
            ev={key:float(p[key]+alpha*(r[key]-p[key])) for key in ('t','Z','P','D','Pdot','Ddot','B','A','ratio_dot','Ddot_stretch','Ddot_transport','Ddot_visc','Q','Qdot','Q_nl','Q_visc','Ldot','B_normalized')}
            # Start of final continuous negative-A interval inside this positive-C episode.
            k0=j-1
            while k0>0 and rows[k0-1]['C']>0 and rows[k0-1]['A']<0:
                k0-=1
            ev['negative_A_lead_sampled']=ev['t']-rows[k0]['t'] if rows[k0]['A']<0 else 0.
            events.append(ev)
    s['capture_version']=6
    s['amplitude']=amplitude
    s['record_cost_doubling']=record_cost(rows,2.)
    s['record_cost_sqrt2']=record_cost(rows,np.sqrt(2.))
    for key in ('projected_Pdot_residual','projected_adv_residual','projected_vorticity_residual'):
        s[key]=max(abs(r[key]) for r in rows)
    # Relative checks, not a continuum pressure convergence certificate.
    s['projected_Pdot_relative']=max(abs(r['projected_Pdot_residual'])/(1+abs(r['Pdot'])) for r in rows)
    assert s['projected_Pdot_relative']<1e-8
    assert s['projected_adv_residual']<1e-8 and s['projected_vorticity_residual']<1e-7
    # Positive-H episodes: exact continuous inequality J(tau)<=J(entry)+int U_+.
    # Sampled linear interpolation and trapezoid ledger, NOT a certified bound.
    episodes=[]; ep=None; total_U=0.; total_rec=0.; total_G=0.; total_H=0.
    def sample(a,b,f): return {k:a[k]+f*(b[k]-a[k]) for k in ('tau','t','H','J','W','U','V','Jtau','Wtau','G','visc_recovery')}
    for a,b in zip(rows,rows[1:]):
        if a['H']<=0 and b['H']<=0: continue
        lo=0. if a['H']>0 else -a['H']/(b['H']-a['H'])
        hi=1. if b['H']>0 else a['H']/(a['H']-b['H'])
        p,q=sample(a,b,lo),sample(a,b,hi)
        if ep is None:
            ep=dict(t_start=p['t'],J_entry=p['J'],H_max=p['H'],J_max=p['J'],U_positive=0.,U_signed=0.,J_damping=0.,W_release=0.,W_net=0.,G_positive=0.,visc_recovery=0.)
        d=q['tau']-p['tau']
        def tr(k): return d*(p[k]+q[k])/2
        def pos(k): return d*(max(p[k],0.)+max(q[k],0.))/2
        ep['U_positive']+=pos('U'); ep['U_signed']+=tr('U')
        ep['J_damping']+=2*d*(p['H']*p['J']+q['H']*q['J'])
        ep['W_release']+=d*(max(-p['Wtau'],0.)+max(-q['Wtau'],0.))/2
        ep['W_net']+=tr('Wtau'); ep['G_positive']+=pos('G'); ep['visc_recovery']+=tr('visc_recovery')
        ep['H_max']=max(ep['H_max'],p['H'],q['H']); ep['J_max']=max(ep['J_max'],p['J'],q['J'])
        ep['t_end']=q['t']; ep['J_end']=q['J']; ep['W_end']=q['W']
        total_U+=pos('U'); total_rec+=tr('visc_recovery'); total_G+=pos('G'); total_H+=tr('H')
        if b['H']<=0:
            episodes.append(ep); ep=None
    if ep is not None: episodes.append(ep)
    for e in episodes:
        e['sampled_barrier']=e['J_entry']+e['U_positive']
        e['barrier_slack']=e['sampled_barrier']-e['H_max']
        e['J_balance_error']=abs(e['J_end']-e['J_entry']-e['U_signed']+e['J_damping'])
    s.update(J_max=max(r['J'] for r in rows),W_max=max(r['W'] for r in rows),
             U_max_Hpositive=max([0.]+[r['U'] for r in rows if r['H']>0]),
             G_max_Hpositive=max([0.]+[r['G'] for r in rows if r['H']>0]),
             U_positive_Hdose=total_U,G_positive_Hdose=total_G,visc_recovery_Hdose=total_rec,
             H_positive_clock_dose=total_H,positive_H_episodes=episodes,
             J_entry_max=max([0.]+[e['J_entry'] for e in episodes]),
             sampled_episode_barrier=max([0.]+[e['sampled_barrier'] for e in episodes]),
             JW_error=max(r['JW_error'] for r in rows),
             JW_derivative_error=max(r['JW_derivative_error'] for r in rows))
    assert s['JW_error']<1e-8 and s['JW_derivative_error']<1e-8
    if case=='recovery':
        n0=seed; z0=.75+1/(4*n0**3); p0=.25; d0=2*nu+nu/(2*n0)
        pd0=5/16-nu; dd0=3*nu/2-6*nu**2-nu**2*n0
        # Compare actual full Galerkin directional derivatives to exact initial invariants.
        exact={'Z':z0,'P':p0,'D':d0,'Pdot':pd0,'Ddot':dd0}
        s['recovery_initial_expected']=exact
        s['recovery_initial_error']=max(abs(rows[0][k]-v) for k,v in exact.items())
        assert s['recovery_initial_error']<1e-8
    s['H_max']=max(r['H'] for r in rows); s['H_min']=min(r['H'] for r in rows)
    s['H_peak_t']=max(rows,key=lambda r:r['H'])['t']
    s['G_max']=max(r['G'] for r in rows)
    s['G_max_positive_H']=max([0.]+[r['G'] for r in rows if r['H']>0])
    s['H_identity_error']=max(r['H_identity_error'] for r in rows)
    s['tau_end']=rows[-1]['tau']; s['tau_budget']=rows[0]['E']/(2*nu)
    s['H_positive_growth_samples']=sum(r['H']>0 and r['Htau']>0 for r in rows)
    s['H_positive_samples']=sum(r['H']>0 for r in rows)
    s['H_rolling_record_count']=0
    peak=max(0.,rows[0]['H']); records=[]; drive=0.; damp=0.; tau_quad=0.; F_H=0.; F_H_pos=0.; herr=0.; ferr=0.
    for p,r in zip(rows,rows[1:]):
        dta=r['tau']-p['tau']
        if dta < -1e-10: raise AssertionError('energy clock reversed')
        drive+=dta*(max(p['G'],0)+max(r['G'],0))/2
        damp+=dta*(p['H_damping']+r['H_damping'])/2
        tau_quad+=dt*(p['Z']+r['Z'])/2
        F_H+=dta*(p['H']+r['H'])/2
        F_H_pos+=dta*(max(p['H'],0)+max(r['H'],0))/2
        herr=max(herr,abs(tau_quad-r['tau']))
        ferr=max(ferr,abs(F_H-r['F_log']))
        if r['H']>peak+1e-10:
            peak=r['H']; records.append(r)
    s['H_rolling_record_count']=len(records)
    s['H_record_last']=({k:records[-1][k] for k in ('t','H','G','Htau','tau','Z')} if records else None)
    s['H_positive_drive_dose']=drive; s['H_quadratic_damping_dose']=damp
    s['tau_ledger_error']=herr; s['F_H_ledger_error']=ferr
    s['F_H_positive']=F_H_pos
    s['H_sampled_source_barrier']=max(max(rows[0]['H'],0.),np.sqrt(s['G_max_positive_H']/4))
    s['H_sampled_source_barrier_slack']=s['H_sampled_source_barrier']-s['H_max']
    # Observed sample barrier only; not a certified between-node or continuum bound.
    assert s['H_identity_error']<1e-8 and s['tau_end']<=s['tau_budget']+1e-9
    s['Q_split_error']=max(r['Q_split_error'] for r in rows)
    s['A_split_error']=max(r['A_split_error'] for r in rows)
    s['Q_min']=min(r['Q'] for r in rows); s['Q_max']=max(r['Q'] for r in rows)
    s['Qdot_min']=min(r['Qdot'] for r in rows); s['Qdot_max']=max(r['Qdot'] for r in rows)
    s['B_positive_C_positive_samples']=sum(r['B']>0 and r['C']>0 for r in rows)
    s['B_nonpositive_C_positive_samples']=sum(r['B']<=0 and r['C']>0 for r in rows)
    s['C_end']=rows[-1]['C']; s['B_end']=rows[-1]['B']; s['Z_peak_t']=max(rows,key=lambda r:r['Z'])['t']
    s['C_peak_t']=max(rows,key=lambda r:r['C'])['t']
    s['B_nonpositive_at_crossings']=sum(e['B']<=0 for e in events)
    s['Qdot_nonpositive_at_crossings']=sum(e['Qdot']<=0 for e in events)
    s['Pdot_nonpositive_at_crossings']=sum(e['Pdot']<=0 for e in events)
    assert s['Q_split_error']<1e-8 and s['A_split_error']<1e-8
    s['C_reversal_events']=events
    s['A_min']=min(r['A'] for r in rows); s['A_max']=max(r['A'] for r in rows)
    s['B_min']=min(r['B'] for r in rows); s['B_max']=max(r['B'] for r in rows)
    s['A_negative_positive_C_samples']=sum(r['A']<0 and r['C']>0 for r in rows)
    for key in ('Ddot_split_error','Ddot_physical_error','Ddot_shell_error'):
        s[key]=max(r[key] for r in rows)
    # Independent temporal check via quadrature on the recorded trajectory.
    for state,deriv in [('D','Ddot'),('C','A'),('P','Pdot'),('Q','Qdot'),('L','Ldot'),('H','Hdot'),('J','Jdot'),('W','Wdot')]:
        ledger=0.; error=0.
        for p,r in zip(rows,rows[1:]):
            ledger+=dt*(p[deriv]+r[deriv])/2
            error=max(error,abs(r[state]-rows[0][state]-ledger))
        s[state+'_time_ledger_error']=error
    assert s['Ddot_split_error']<1e-8 and s['Ddot_physical_error']<1e-8 and s['Ddot_shell_error']<1e-8
    if case=='beltrami':
        s['analytic_A_error']=max(abs(r['A']) for r in rows)
        s['analytic_Ddot_error']=max(abs(r['Ddot']+2*nu*r['D']) for r in rows)
        assert s['analytic_A_error']<1e-10 and s['analytic_Ddot_error']<1e-10
    if case=='shear':
        s['analytic_shear_Z_error']=max(abs(r['Z']-((4/5)*np.exp(-2*nu*r['t'])+(9/5)*np.exp(-18*nu*r['t']))/2) for r in rows)
        # Exact two-mode shear: initial E=.5, weights .8 and .2.
        assert s['analytic_shear_Z_error']<1e-7
        assert s['Qdot_max']<1e-10
    if case=='beltrami': s['analytic_Z_error']=max(abs(r['Z']/rows[0]['Z']-np.exp(-2*nu*r['t'])) for r in rows)
    out.mkdir(parents=True,exist_ok=True)
    with (out/'history.csv').open('w') as f: wr=csv.DictWriter(f,fieldnames=rows[0]); wr.writeheader(); wr.writerows(rows)
    (out/'summary.json').write_text(json.dumps(s,indent=2)); print(json.dumps(s),flush=True)
    assert s['E_error']<1e-9 and s['Z_error']<1e-8 and s['div']<1e-10
    if case=='beltrami': assert s['analytic_Z_error']<1e-8

if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('--n',type=int,default=24); p.add_argument('--nu',type=float,default=.02); p.add_argument('--case',choices=['tg','random','beltrami','shear','mixed','recovery'],default='tg'); p.add_argument('--seed',type=int,default=17); p.add_argument('--dt',type=float,default=.01); p.add_argument('--T',type=float,default=.5); p.add_argument('--out',type=Path,default=Path('capture-out')); p.add_argument('--amplitude',type=float,default=1.); a=p.parse_args(); assert a.n>=12 and a.nu>0 and a.dt>0 and a.T>=a.dt
    run(a.n,a.nu,a.case,a.dt,a.T,a.out,a.seed,a.amplitude)

