#!/usr/bin/env python3
"""Read-only continuum-polynomial audit of actual forced TG saved states.
No time integration or regenerated checkpoints. Normalized torus measure.
Exact retained support |k_i|<=K; use m>4K for quartic integrals and
all quadratic outputs. Remainder of cubic tangent outside |k_i|<=K
cannot contribute to <a,b'>; no alias into this support when m>4K.
"""
import argparse,csv,hashlib,json,sys
from pathlib import Path
import numpy as np
from scipy import fft
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tg_causal_verification'))
from pseudo_tg import Grid,initial,pad_state,fftn,ifftn,cross,dot

def audit(U,F,g,nu):
    m=fft.next_fast_len(4*g.K+2)
    if m%2: m=fft.next_fast_len(m+1)
    assert m>4*g.K
    h=Grid(m); V=pad_state(U,g,m); f=pad_state(F,g,m)
    a=h.k2*V
    b,u,om=h.nonlinear(V,False)
    support2=(abs(h.kx)<=2*g.K)&(abs(h.ky)<=2*g.K)&(h.kz<=2*g.K)
    b*=support2
    w=b-nu*a+f
    bp=h.tangent_nl(V,w,u,om,False)
    P=h.ip(a,b); D=nu*h.norm2(a); FZ=h.ip(a,f); W=h.ip(V,f)
    Z=h.ip(V,a); E=h.norm2(V)/2
    Pp=h.ip(h.k2*w,b)+h.ip(a,bp)
    Dn=2*nu*h.ip(a,h.k2*b)
    Dv=-2*nu**2*h.ip(a,h.k2*a)
    Df=2*nu*h.ip(a,h.k2*f)
    Dp=2*nu*h.ip(a,h.k2*w)
    FZp=h.ip(h.k2*w,f)
    Wp=h.ip(w,f)
    grad=np.stack([h.grad(V,j) for j in range(3)],axis=1)
    S=.5*(grad+grad.swapaxes(0,1))
    vS=np.einsum('ijxyz,jxyz->ixyz',S,om,optimize=True)
    stretch=float(np.mean(dot(vS,vS)))
    q=np.einsum('ijxyz,jixyz->xyz',grad,grad,optimize=True)
    phat=fftn(q)*h.ik2
    pres=viscS=forceS=0.
    for i in range(3):
        for j in range(3):
            kij=ifftn(-h.k[i]*h.k[j]*phat,m)
            pres-=float(np.mean(om[i]*om[j]*kij))
            laps=ifftn(-.5j*h.k2*(h.k[j]*V[i]+h.k[i]*V[j]),m)
            viscS+=nu*float(np.mean(om[i]*om[j]*laps))
            fs=ifftn(.5j*(h.k[j]*f[i]+h.k[i]*f[j]),m)
            forceS+=float(np.mean(om[i]*om[j]*fs))
    lap_om=ifftn(-h.k2*h.curl(V),m)
    viscO=2*nu*float(np.mean(dot(lap_om,vS)))
    forceO=2*float(np.mean(dot(ifftn(h.curl(f),m),vS)))
    adv=np.einsum('ijxyz,jxyz->ixyz',grad,u,optimize=True)
    advhat=fftn(-adv)
    pgrad=1j*np.stack([k*phat for k in h.k])
    projection_err=h.norm2(advhat-pgrad-b)**.5/max(h.norm2(b)**.5,1e-300)
    # Independent material decomposition, no pointwise sign assumptions.
    signed=stretch+pres+viscO+viscS+forceO+forceS
    material_err=Pp-signed
    Hp=Pp-Dp+FZp
    assert abs(material_err)<1e-10*max(1.,abs(Pp),abs(stretch),abs(pres),abs(viscO),abs(viscS),abs(forceO),abs(forceS))
    assert abs(Dp-Dn-Dv-Df)<1e-10*max(1.,abs(Dp),abs(Dn),abs(Dv),abs(Df))
    assert projection_err<1e-10
    assert abs(FZ-3*W)<1e-10 and abs(FZp-3*Wp)<1e-10
    assert abs(Wp-(h.ip(b,f)-3*nu*W+h.norm2(f)))<1e-10
    assert abs(h.ip(V,b))<1e-10
    # True signed global helicity-sector transfers, grouped before absolute values.
    ik=np.divide(1.,np.sqrt(h.k2),out=np.zeros_like(h.k2),where=h.k2>0)
    cv=h.curl(V); up=.5*(V+cv*ik); um=.5*(V-cv*ik)
    del grad,S,vS,q,phat,lap_om,adv,advhat,pgrad,cv,om,u
    pp=ifftn(up,m); pm=ifftn(um,m)
    op=ifftn(h.curl(up),m); omm=ifftn(h.curl(um),m)
    bpp=h.project(fftn(cross(pp,op)))*support2
    bmm=h.project(fftn(cross(pm,omm)))*support2
    bpm=h.project(fftn(cross(pp,omm)+cross(pm,op)))*support2
    low=h.k2<=3
    helical=[dict(P=h.ip(a,g0),low=h.ip(V*low,g0),high=h.ip(V*(~low),g0)) for g0 in (bpp,bmm,bpm)]
    helerr=h.norm2(b-bpp-bmm-bpm)**.5/max(h.norm2(b)**.5,1e-300)
    assert helerr<1e-10
    m1=Z/(2*E); variance=D/(2*nu*E)-m1*m1
    return dict(pad=m,E=E,Z=Z,P=P,D=D,force_enstrophy=FZ,force_work=W,
        H_internal=P-D,H_total=P-D+FZ,Hprime_full=Hp,Pprime=Pp,Dprime=Dp,
        stretch2=stretch,pressure_signed=pres,visc_omega=viscO,visc_strain=viscS,
        forcing_omega=forceO,forcing_strain=forceS,forcing_Hprime=FZp,
        Dprime_nonlinear=Dn,Dprime_viscous=Dv,Dprime_forcing=Df,
        workprime=Wp,workprime_nonlinear=h.ip(b,f),workprime_viscous=-3*nu*W,workprime_direct=h.norm2(f),
        Pprime_material_residual=material_err,Dprime_split_residual=Dp-Dn-Dv-Df,
        pressure_projection_relerr=projection_err,helical_reconstruction_relerr=helerr,
        centroid=m1,variance=variance,
        **{f'helical_{name}_{k}':v for name,d in zip(('pp','mm','mixed'),helical) for k,v in d.items()})

def run(root,out):
    out.mkdir(parents=True,exist_ok=True)
    ledger=list(root.rglob('ledger.csv'));assert len(ledger)==1
    with ledger[0].open() as fp: rows=[{k:(v if k=='reason' else float(v)) for k,v in x.items()} for x in csv.DictReader(fp)]
    assert len(rows)==251 and abs(rows[0]['t']-1)<1e-12 and abs(rows[-1]['t']-6)<1e-12
    fields=sorted(root.rglob('field_*.npz'));assert len(fields)==6
    result=[]
    for p in fields:
        with np.load(p,allow_pickle=False) as z:
            g=Grid(int(z['n']));assert g.K==int(z['K'])
            nu=float(z['nu']);gamma=float(z['gamma']);t=float(z['t'])
            U=z['u_rfft'];F=z['f_rfft']
            assert abs(nu-.04)<1e-15 and abs(gamma-.18)<1e-15
            assert np.max(abs(F-gamma*initial(g)))<1e-12
            row=min(rows,key=lambda a:abs(a['t']-t));assert abs(row['t']-t)<1e-10
            a=audit(U,F,g,nu)
        for k in ('E','Z','P','D','force_enstrophy','force_work','H_internal','H_total'):
            assert abs(a[k]-row[k])<1e-10*max(1,abs(row[k])),k
        a.update(t=t,n=g.n,dt=row['dt'],field_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),
                 Hprime_galerkin=row['Hprime_total'],Hprime_full_minus_galerkin=a['Hprime_full']-row['Hprime_total'])
        result.append(a);print('FORCED_FULL_AUDIT',json.dumps(a),flush=True)
    # Signed time integration from all 251 actual diagnostic rows (trapezoid, not exact continuum).
    def phase(a,b):
        r=[x for x in rows if a-1e-12<=x['t']<=b+1e-12]
        integ=lambda f:float(sum((v['t']-u['t'])*(f(u)+f(v))/2 for u,v in zip(r,r[1:])))
        first,last=r[0],r[-1]
        d=dict(t0=first['t'],t1=last['t'],delta_E=last['E']-first['E'],delta_Z=last['Z']-first['Z'],
               exact_discrete_work=last['force_work_cumulative']-first['force_work_cumulative'],
               exact_discrete_loss=last['energy_dissipated']-first['energy_dissipated'],
               delta_high_E=last['high_E']-first['high_E'],transfer_high=integ(lambda x:x['transfer_high']),
               high_viscous=integ(lambda x:.04*x['high_Z']),P_time=integ(lambda x:x['P']),
               D_time=integ(lambda x:x['D']),force_enstrophy_time=integ(lambda x:x['force_enstrophy']),
               Jtotal_sampled=integ(lambda x:max(x['H_total'],0)**2/x['Z']**3),
               Jinternal_sampled=integ(lambda x:max(x['H_internal'],0)**2/x['Z']**3))
        d['high_ledger_quadrature_residual']=d['delta_high_E']-d['transfer_high']+d['high_viscous']
        d['Z_ledger_quadrature_residual']=d['delta_Z']-2*(d['P_time']-d['D_time']+d['force_enstrophy_time'])
        return d
    phases=[phase(a,b) for a,b in ((1,2.28),(2.28,3.76),(3.76,6),(1,6))]
    events={}
    for k in ('E','Z','H_total','Hprime_total','P','D','high_E','high_Edot','transfer_high'):
        r=max(rows,key=lambda x:x[k]);events[k+'_sampled_max']=[r['t'],r[k]]
    for k in ('Hprime_total','high_Edot','H_total'):
        events[k+'_sampled_crossings']=[[a['t'],b['t'],a[k],b[k]] for a,b in zip(rows,rows[1:]) if (a[k]>0)!=(b[k]>0)]
    with (out/'signed_fields.csv').open('w') as fp:
        wr=csv.DictWriter(fp,fieldnames=result[0]);wr.writeheader();wr.writerows(result)
    summary=dict(n=result[0]['n'],dt=result[0]['dt'],actual_fields=len(result),actual_rows=len(rows),events=events,phases=phases)
    (out/'cycle.json').write_text(json.dumps(summary,indent=2));print('FORCED_CYCLE',json.dumps(summary),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path);p.add_argument('--out',type=Path);p.add_argument('--smoke',action='store_true');a=p.parse_args()
    if a.smoke:
        g=Grid(16);U=initial(g);d=audit(U,.18*U,g,.04)
        assert abs(d['H_total']-.045)<1e-12
        print('SMOKE_OK',json.dumps(d))
    else:run(a.root,a.out)
