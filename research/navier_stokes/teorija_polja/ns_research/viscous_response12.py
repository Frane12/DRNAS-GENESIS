"""Measure—not certify—signed budgets along one matched existing DRNAS TG integrator."""
import argparse,csv,hashlib,json,math,os
from pathlib import Path
import numpy as np
from scipy.fft import fftn,ifftn
from local_nonlocal_feedback10 import filter_s,pad
def engine(path):
    # Existing checkpoint setup loads canonical TG field, and reuses the SLOW-HIGH32 RHS.
    marker="targets=[0,round("
    src=path.read_text();assert src.count(marker)==1
    # Force the SAME original 64-point reference normalization on both N=48 and N=64.
    src=src.replace('refN=min(N,64)','refN=64 if N>=32 else N')
    out=dict(__file__=str(path),__name__='temporal_existing_engine')
    exec(compile(src.split(marker)[0],str(path),'exec'),out)
    return {**out['g'],**out}
def measure(u,nu,b,threshold,extra_pad=0,gradient_response=True):
    n=max(u.shape[-1],4*b+4)+extra_pad; assert n%2==0 and n>4*b
    uh=pad(u,n); f=np.rint(np.fft.fftfreq(n)*n)
    k=(f[:,None,None],f[None,:,None],f[None,None,:]);q2=sum(x*x for x in k)
    mask=np.logical_and.reduce(np.broadcast_arrays(*(abs(z)<=b for z in k)))
    assert np.max(abs(uh[:,~mask]))<1e-12
    def ir(x):return ifftn(x,axes=(-3,-2,-1),norm='forward',workers=2).real
    def fr(x):return fftn(x,axes=(-3,-2,-1),norm='forward',workers=2)
    def curl(x):return np.array([1j*(k[i-2]*x[i-1]-k[i-1]*x[i-2]) for i in range(3)])
    v=ir(uh);wh=curl(uh);w=ir(wh)
    grad_u=np.array([[ir(1j*k[j]*uh[i]) for j in range(3)] for i in range(3)])
    adv=np.array([fr(-sum(v[j]*grad_u[i,j] for j in range(3))) for i in range(3)])
    lam=sum(k[i]*adv[i] for i in range(3))/np.where(q2>0,q2,1.)
    pressure_rhs=-np.array([ki*lam for ki in k]); visc_rhs=-nu*q2*uh
    rhs=adv+pressure_rhs+visc_rhs
    pressure_source=fr(sum(grad_u[i,j]*grad_u[j,i] for i in range(3) for j in range(3)))
    assert np.max(abs(pressure_source+1j*q2*lam))<1e-8*(1+np.max(abs(pressure_source)))
    prhs=rhs*mask
    wt=ir(curl(rhs)); wtp=ir(curl(prhs));z=np.sum(w*w,axis=0)/2;Z=float(np.mean(z))
    zt=np.sum(w*wt,axis=0);ztp=np.sum(w*wtp,axis=0)
    wstretch=np.einsum('ijxyz,jxyz->ixyz',grad_u,w)
    wvisc=ir(-nu*q2*wh)
    recovery=float(2*nu**2*np.sum(q2*q2*np.sum(abs(wh)**2,axis=0)))
    gz=[np.sum(w*ir(1j*kj*wh),axis=0) for kj in k]
    diss=nu*sum(np.sum(ir(1j*kj*wh)**2,axis=0) for kj in k)
    D=float(np.mean(diss));D1=float(2*nu*np.real(np.sum(q2*np.sum(wh.conj()*curl(rhs),axis=0))))
    assert np.isclose(D1,2*nu*np.real(np.sum(q2*np.sum(wh.conj()*curl(prhs),axis=0))),rtol=1e-11,atol=1e-10)
    response={}
    if gradient_response:
        # Fixed-state Eulerian split; the threshold indicator itself is not differentiated.
        # Mark transition and unresolved rows; their moving-interface term is not certified.
        s=np.sum(w*w,axis=0); resolved=s>1e-20*max(float(s.max()),1.)
        den=np.where(resolved,s,1.)
        modes={'nonlinear_full':curl(rhs+nu*q2*uh),
               'nonlinear_projected':curl(prhs+nu*q2*uh),
               'viscous':-nu*q2*wh}
        response['omega_unresolved_fraction']=float(np.mean(~resolved))
        for label,wh_t in modes.items():
            w_t=ir(wh_t); ds=2*np.sum(w*w_t,axis=0)
            mag=direct=unresolved=mag_value=dir_value=unresolved_value=0.
            for j in range(3):
                g=ir(1j*k[j]*wh); gt=ir(1j*k[j]*wh_t)
                a=np.sum(w*g,axis=0); ap=np.sum(w_t*g+w*gt,axis=0)
                all_rate=2*nu*np.sum(g*gt,axis=0)
                dm=nu*(2*a*ap/den-a*a*ds/den**2)
                m=nu*a*a/den; total=nu*np.sum(g*g,axis=0)
                mag+=float(np.mean(np.where(resolved,dm,0.)))
                direct+=float(np.mean(np.where(resolved,all_rate-dm,0.)))
                unresolved+=float(np.mean(np.where(resolved,0.,all_rate)))
                mag_value+=float(np.mean(np.where(resolved,m,0.)))
                dir_value+=float(np.mean(np.where(resolved,total-m,0.)))
                unresolved_value+=float(np.mean(np.where(resolved,0.,total)))
            expected=float(2*nu*np.real(np.sum(q2*np.sum(wh.conj()*wh_t,axis=0))))
            assert abs(expected-mag-direct-unresolved)<1e-8*(1+abs(mag)+abs(direct)+abs(unresolved))
            response.update({f'Dprime_{label}_magnitude':mag,f'Dprime_{label}_direction':direct,
                             f'Dprime_{label}_unresolved':unresolved,f'Dprime_{label}_total':expected})
            response.update(D_magnitude=mag_value,D_direction=dir_value,D_unresolved=unresolved_value)
        assert abs(D-mag_value-dir_value-unresolved_value)<1e-9*(1+abs(D))
    r=np.clip(z/threshold-1,0,1); chi=r**2*(3-2*r); chip=6*r*(1-r)/threshold
    # Weighted moving core χ(z): a smooth level-set selector, not a material volume.
    # Moving-mask derivative uses projected tangent on the archived path. Full PDE
    # commutator residual explicitly accounts for projection in this nonpolynomial weighting.
    mask_t=float(np.mean(z*chip*ztp))
    mask_adv=float(np.mean(z*chip*sum(v[j]*gz[j] for j in range(3))))
    mask_diff=float(-nu*np.mean(chip*sum(g*g for g in gz)))
    projection=float(np.mean(chi*(ztp-zt)))
    core_rate=float(np.mean(chi*ztp))+mask_t
    Bf=np.zeros_like(z); ans=[]
    for R in (0.,.25,.5):
        m=np.ones_like(q2) if R==0 else 1-filter_s(R*np.sqrt(q2))
        density=np.zeros_like(z); B1=Bg=0.
        b_pressure=b_viscous=b_stretch=b_comm=0.
        for i in range(3):
            for j in range(i,3):
                fac=(1 if i==j else 2)
                def strain(y):return ir(.5j*m*(k[j]*y[i]+k[i]*y[j]))
                S=strain(uh); density+=fac*w[i]*w[j]*S
                B1+=fac*np.mean((wt[i]*w[j]+w[i]*wt[j])*S+w[i]*w[j]*strain(rhs))
                Bg+=fac*np.mean((wtp[i]*w[j]+w[i]*wtp[j])*S+w[i]*w[j]*strain(prhs))
                if R:
                    Sh=.5j*m*(k[j]*uh[i]+k[i]*uh[j]); ww=fac*w[i]*w[j]
                    deformation=-.5*sum(grad_u[i,h]*grad_u[h,j]+grad_u[j,h]*grad_u[h,i] for h in range(3))
                    Sd=ir(m*fr(deformation))
                    b_pressure+=np.mean(ww*strain(pressure_rhs))
                    b_viscous+=np.mean(ww*ir(-nu*q2*Sh)+fac*(wvisc[i]*w[j]+w[i]*wvisc[j])*S)
                    b_stretch+=np.mean(ww*Sd+fac*(wstretch[i]*w[j]+w[i]*wstretch[j])*S)
                    b_comm+=np.mean(ww*(strain(adv)-Sd+sum(v[h]*ir(1j*k[h]*Sh) for h in range(3))))
        B=float(np.mean(density))
        if R==0:
            Bfull=B; Bf[:]=density
            assert np.isclose(np.mean(ztp),B-D,rtol=1e-9,atol=1e-9)
            continue
        parts=(b_pressure,b_viscous,b_stretch,b_comm)
        split_defect=float(B1-sum(parts))
        assert abs(split_defect)<1e-8*(1+sum(abs(x) for x in parts))
        H=B-D; q=H/Z**2
        coreB=float(np.mean(chi*density)); corefar=float(np.mean(chi*(Bf-density)))
        coreD=float(np.mean(chi*diss))
        # Nonpolynomial mask: this is a measured quadrature defect, not certified.
        cres=core_rate-(coreB+corefar-coreD+mask_t+mask_adv+mask_diff+projection)
        ans.append(dict(R=R,Z=Z,Bnear=B,Bfar=Bfull-B,D=D,H=H,Q=q,
          g_projected=(Bg-D1)/Z**3,g_full_frozen=(B1-D1)/Z**3,
          Bnear_prime_projected=float(Bg),Bnear_prime_full_frozen=float(B1),Dprime=D1,Dprime_viscous_recovery=recovery,
          Bnear_prime_full_pressure=float(b_pressure),Bnear_prime_full_viscous=float(b_viscous),
          Bnear_prime_full_deformation=float(b_stretch),Bnear_prime_full_filter_commutator=float(b_comm),
          Bnear_prime_full_split_defect=split_defect,
          core_Z=float(np.mean(chi*z)),core_fraction=float(np.mean(chi)),
          core_Bnear=coreB,core_Bfar=corefar,core_D=coreD,core_rate=core_rate,
          chi_t=mask_t,chi_transport=mask_adv,chi_diffusion=mask_diff,
          core_projection=projection,core_quadrature_residual=cres,**response))
    return ans
def integrate(rows):
    byR={}
    for R in (.25,.5):
        a=[r for r in rows if r['R']==R]; doses=[]; events=[]; cur=None
        for l,r in zip(a,a[1:]):
            q0,q1=l['Q'],r['Q']
            if max(q0,q1)<=0:continue
            u,v=0.,1.
            if q0<0:u=-q0/(q1-q0)
            if q1<0:v=-q0/(q1-q0)
            h=r['t']-l['t']
            def lin(key,s):return (1-s)*l[key]+s*r[key]
            def product(k1,k2):
                # Exact integral for two piecewise linear diagnostic channels.
                a0,a1=lin(k1,u),lin(k1,v);b0,b1=lin(k2,u),lin(k2,v)
                return h*(v-u)*(2*a0*b0+a0*b1+a1*b0+2*a1*b1)/6
            out=dict(t0=l['t']+h*u,t1=l['t']+h*v,Jnear=0.,
                     signed_projected=product('g_projected','Z'),signed_full_frozen=product('g_full_frozen','Z'),
                     cross_far=0.)
            # Midpoint Simpson is exact for piecewise-linear q² Z (a cubic).
            out['Jnear']=h*(v-u)*sum(weight*lin('Q',s)**2*lin('Z',s) for weight,s in [(1,u),(4,(u+v)/2),(1,v)])/6
            out['cross_far']=h*(v-u)*sum(weight*lin('Q',s)*lin('Qfar',s)*lin('Z',s) for weight,s in [(1,u),(4,(u+v)/2),(1,v)])/6
            doses.append(out)
            if cur is None or abs(cur['t1']-out['t0'])>1e-12 or q0==0:
                cur=dict(t0=out['t0'],t1=out['t0'],Jnear=0.,signed_projected=0.,signed_full_frozen=0.,cross_far=0.);events.append(cur)
            cur['t1']=out['t1']
            for key in ('Jnear','signed_projected','signed_full_frozen','cross_far'):cur[key]+=out[key]
        for event in events:
            event['left_censored']=event['t0']==a[0]['t'] and a[0]['Q']>0
            event['right_censored']=abs(event['t1']-a[-1]['t'])<1e-12 and a[-1]['Q']>0
        acc={k:math.fsum(d[k] for d in doses) for k in ('Jnear','signed_projected','signed_full_frozen','cross_far')}
        identity=max(a[-1]['Q'],0)-max(a[0]['Q'],0)+2*(acc['Jnear']+acc['cross_far'])
        byR[str(R)]=dict(**acc,episodes=events,projected_identity_residual=identity-acc['signed_projected'],
                         core_max_abs_sample_residual=max(abs(r['core_quadrature_residual']) for r in a))
    return byR
def main():
    p=argparse.ArgumentParser();p.add_argument('--engine',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--output-stride',type=int,default=1);p.add_argument('--gradient-stride',type=int,default=1);p.add_argument('--extra-pad',type=int,default=0);p.add_argument('--samples',type=int,default=144);p.add_argument('--max-dt',type=float,default=.001);p.add_argument('--dt-factor',type=float,default=1.)
    a=p.parse_args();assert a.output_stride>=1 and a.samples%a.output_stride==0 and a.gradient_stride>=1 and a.samples>=2 and a.max_dt>0 and 0<a.dt_factor<=1 and a.extra_pad>=0 and a.extra_pad%2==0;a.out.mkdir(parents=True,exist_ok=True)
    g=engine(a.engine);u=g['u'];nu=g['nu'];rhs=g['rhs'];proj=g['proj'];b=g['b']
    dur=g['duration'];t=0.;steps=0;rows=[];realized_max_dt=0.
    threshold=float(g['Y0']) # 2 × initial mean z, frozen across same-input runs.
    for sample,target in enumerate(np.linspace(0,dur,a.samples+1)):
        while t<target-1e-14:
            adaptive_cap=min(a.max_dt,.35/(g['N']*max(g['peak'](g['inv'](u)),1e-12)),.6/(nu*g['K2'][g['mask']].max()))
            dt=min(a.dt_factor*adaptive_cap,target-t)
            w=rhs(u);x=rhs(u+dt*w/2);y=rhs(u+dt*x/2);z=rhs(u+dt*y)
            u=proj(u+dt*(w+2*x+2*y+z)/6); t+=dt;steps+=1;realized_max_dt=max(realized_max_dt,dt)
        t=float(target)
        if sample%a.output_stride:continue
        for row in measure(u,nu,b,threshold,a.extra_pad,sample%a.gradient_stride==0 or sample==a.samples):
            row.update(t=t,tau_turnover=t*g['U']/g['ell'],Qfar=row['Bfar']/row['Z']**2)
            rows.append(row)
    with (a.out/'local-temporal.csv').open('w',newline='') as fh:
        writer=csv.DictWriter(fh,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
    grad=[r for r in rows if r['R']==.25 and 'D_magnitude' in r]
    gradient_budget={}
    for key in ('magnitude','direction','unresolved','total'):
        gsum=lambda mode:float(np.trapezoid([r[f'Dprime_{mode}_{key}'] for r in grad],[r['t'] for r in grad]))
        drift=(grad[-1]['D' if key=='total' else f'D_{key}']-grad[0]['D' if key=='total' else f'D_{key}'])
        vp,vg,vf=gsum('viscous'),gsum('nonlinear_projected'),gsum('nonlinear_full')
        gradient_budget[key]=dict(projected_nonlinear=vg,full_frozen_nonlinear=vf,viscous=vp,
                                  endpoint_delta=drift,projected_drift_residual=drift-vg-vp)
    report=dict(gradient_budget=gradient_budget,gradient_diagnostic_samples=len(grad),N=g['N'],nu=nu,steps=steps,diagnostic_samples=a.samples//a.output_stride+1,integration_time_nodes=a.samples+1,max_dt=a.max_dt,dt_factor=a.dt_factor,realized_max_dt=realized_max_dt,extra_pad=a.extra_pad,gradient_stride=a.gradient_stride,T=dur,threshold=threshold,
        source_hash=g['input_sha256'],source_path=str(a.engine),scope='sampled T3 Galerkin trajectory; full tangent at frozen states only; interpolation is not interval enclosure',budgets=integrate(rows),decimated_budgets=integrate([r for j,r in enumerate(rows) if j//2%2==0]) if (a.samples//a.output_stride)%2==0 else None)
    (a.out/'local-temporal.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    print(json.dumps(report,allow_nan=False),flush=True)
if __name__=='__main__':main()
