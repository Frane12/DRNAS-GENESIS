"""CAPTURE-GEOMETRY01: passive geometry ledger on the unified Galerkin trajectory."""
import argparse
import math
import json
from pathlib import Path
import numpy as np
from common import require, save
from capture_run import compute
import autoflag

FLOORS=(1e-2,1e-4,1e-6)

def metrics(u,w,sw,lap,k,mask,nu):
    fft=lambda a: np.fft.fftn(a,axes=(-3,-2,-1),norm='forward')
    inv=lambda a: np.fft.ifftn(a,axes=(-3,-2,-1),norm='forward').real
    r=np.sqrt(np.sum(w*w,axis=0))
    peak=float(r.max())
    require(peak>0 and np.isfinite(peak),'zero or invalid vorticity')
    xi=np.divide(w,r,out=np.zeros_like(w),where=r>0)
    wh=fft(w)
    perp2=np.zeros_like(r)
    grad2=np.zeros_like(r)
    radial2=np.zeros_like(r)
    adv=np.zeros_like(w)
    for j in range(3):
        dw=inv(1j*k[j]*wh)
        radial=np.sum(xi*dw,axis=0)
        perp=dw-xi*radial
        perp2+=np.sum(perp*perp,axis=0)
        grad2+=np.sum(dw*dw,axis=0)
        radial2+=radial**2
        adv+=u[j]*dw
    # Projected vs unprojected vorticity RHS: retained modes only.
    raw=sw-adv
    trunc=inv(fft(raw)*mask)-raw
    idx=np.unravel_index(np.argmax(r),r.shape)
    result={'omega_peak':peak,
            'geometry_integrated':float(nu*np.mean(perp2)),
            'gradient_split_error':float(np.max(abs(grad2-radial2-perp2))/max(1.,grad2.max())),
            'projection_residual_max':float(np.sqrt(np.sum(trunc**2,axis=0)).max())}
    # At exact zeros xi is undefined. All divided diagnostics are explicitly restricted.
    for floor in FLOORS:
        valid=r>=floor*peak
        rv=r[valid]
        a=np.sum(xi[:,valid]*sw[:,valid],axis=0)/rv
        d=nu*perp2[valid]/rv**2
        correction=np.sum(xi[:,valid]*trunc[:,valid],axis=0)/rv
        eff=a-d
        tag='f'+str(int(-math.log10(floor)))
        result.update({tag+'_A':float(max(0.,eff.max())),
                       tag+'_A_projected':float(max(0.,(eff+correction).max())),
                       tag+'_stretch_max':float(a.max()),
                       tag+'_projection_rate_max':float(np.max(abs(correction))),
                       tag+'_positive_fraction':float(np.mean(eff>0)),
                       tag+'_support_fraction':float(np.mean(valid))})
    rv=r[idx]
    v=xi[(slice(None),)+idx]
    a=float(v@sw[(slice(None),)+idx]/rv)
    d=float(nu*perp2[idx]/rv**2)
    diff=float(nu*(v@lap[(slice(None),)+idx])/rv)
    correction=float(v@trunc[(slice(None),)+idx]/rv)
    result.update(peak_stretch=a,peak_direction_damping=d,peak_effective=a-d,
                  peak_radial_diffusion=diff+d,peak_projection_rate=correction,
                  peak_projected_material_log_rate=a+diff+correction)
    require(all(math.isfinite(x) for x in result.values()),'nonfinite geometry')
    require(result['gradient_split_error']<1e-10,'gradient split failed')
    return result

def selftest():
    n=24
    k=np.array(np.meshgrid(*[np.rint(np.fft.fftfreq(n,1/n))]*3,indexing='ij'))
    mask=np.max(abs(k),axis=0)<n/3
    x,y,z=np.meshgrid(*[2*np.pi*np.arange(n)/n]*3,indexing='ij')
    w=np.array([np.sin(z),np.cos(z),0*z])
    zero=np.zeros_like(w)
    g=metrics(zero,w,zero,-w,k,mask,.01)
    assert abs(g['peak_direction_damping']-.01)<1e-12
    assert abs(g['peak_effective']+.01)<1e-12
    assert abs(g['peak_radial_diffusion'])<1e-12
    assert abs(g['geometry_integrated']-.01)<1e-12
    w=np.array([np.sin(z),0*z,0*z])
    g=metrics(zero,w,zero,-w,k,mask,.01)
    assert abs(g['peak_direction_damping'])<1e-12
    assert abs(g['peak_effective'])<1e-12
    print('PASS rotating direction and fixed direction controls')

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--case',choices=['tg','mixed','random','shear','beltrami'],default='tg')
    p.add_argument('--n',type=int,default=48)
    p.add_argument('--nu',default='1/100')
    p.add_argument('--T',type=float,default=1.1)
    p.add_argument('--steps',type=int,default=440)
    p.add_argument('--amplitude',type=float,default=2.)
    p.add_argument('--seed',type=int,default=17)
    p.add_argument('--out',type=Path)
    p.add_argument('--selftest',action='store_true')
    a=p.parse_args()
    selftest()
    if a.selftest: return
    require(a.out is not None,'output required')
    rows=[]
    base=autoflag.load_base()
    original=base.run
    def wrapped(*args,**kwargs):
        observer=kwargs['observer']
        def audit(row,ah,u,w,sw,lap,k,mask,q,dt,nu):
            g=metrics(u,w,sw,lap,k,mask,nu)
            g['t']=float(row['t'])
            g['Z']=float(row['Z'])
            g['E']=float(row['E'])
            g['cfl_adv']=float(dt*np.max(np.sum(abs(u),axis=0))*a.n/(2*np.pi))
            g['cfl_visc']=float(dt*nu*np.max(q[mask]))
            rows.append(g)
            # Keep original solver history untouched; CAPTURE flags see new scalar fields.
            observer(dict(row,**{'geometry_'+key:v for key,v in g.items()}),ah,u,w,sw,lap,k,mask,q,dt,nu)
        kwargs['observer']=audit
        return original(*args,**kwargs)
    autoflag.load_base=lambda:base
    base.run=wrapped
    spec=dict(case=a.case,n=a.n,nu=a.nu,T=a.T,steps=a.steps,amplitude=a.amplitude,seed=a.seed)
    try:
        report=compute(a.out,spec)
    finally:
        base.run=original
        if rows and a.out.exists():
            (a.out/'geometry_stream.jsonl').write_text(''.join(json.dumps(r,allow_nan=False)+'\n' for r in rows))
    require(len(rows)==a.steps+1,'truncated geometry')
    t=np.array([r['t'] for r in rows])
    def dose(key):
        return float(np.trapezoid([r[key] for r in rows],t))
    peak=int(np.argmax([r['omega_peak'] for r in rows]))
    thresholds=[]
    target=rows[0]['omega_peak']*2**.25
    for i,r in enumerate(rows[1:],1):
        while r['omega_peak']>=target:
            thresholds.append(dict(index=len(thresholds)+1,threshold=target,t_left=rows[i-1]['t'],t_right=r['t'],
                                   E=r['E'],Z=r['Z'],peak_effective=r['peak_effective'],
                                   peak_direction_damping=r['peak_direction_damping']))
            target*=2**.25
    summary=dict(scope='SAMPLED_ONLY',regularity_R3='OPEN',universal_bound='UNKNOWN',
                 support_floors=list(FLOORS),samples=len(rows),peak=rows[peak],final=rows[-1],
                 dose={key:dose(key) for key in ('f2_A','f4_A','f6_A','f2_A_projected','f4_A_projected','f6_A_projected')},
                 omega_quarter_octave_records=thresholds,
                 max_gradient_split_error=max(r['gradient_split_error'] for r in rows),
                 max_projection_residual=max(r['projection_residual_max'] for r in rows),
                 native=report,
                 note='Restricted grid samples and trapezoid integrals, not continuum suprema or certified bounds.')
    save(a.out/'geometry_report.json',summary)
    print('CAPTURE_GEOMETRY01_RESULT '+json.dumps(summary,allow_nan=False))

if __name__=='__main__': main()
