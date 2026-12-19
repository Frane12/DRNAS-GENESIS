"""GEOMETRY02: snapshot-only archive audit and matched random-field refinement.
Uses the memory-conscious real FFT Galerkin solver. Sampled research, not a proof.
"""
import argparse
import json
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'evidence' / 'ADVERSARIAL-REFINEMENT'))
from refine import Grid, run, fingerprint

FLOORS=(1e-2,1e-4,1e-6)

def metrics(g,v,nu):
    u,w=g.physical(v)
    r=np.sqrt(np.sum(w*w,axis=0))
    peak=float(r.max())
    if not np.isfinite(peak) or peak<=0: raise ValueError("invalid vorticity")
    xi=np.divide(w,r,out=np.zeros_like(w),where=r>0)
    stretch=np.zeros_like(r); geom=np.zeros_like(r); grad2=np.zeros_like(r)
    radial2=np.zeros_like(r); transport=np.zeros_like(r)
    wh=np.empty_like(v)
    for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]:
        wh[i]=1j*(g.k[j]*v[k]-g.k[k]*v[j])
    for j in range(3):
        radial=np.zeros_like(r)
        dw=np.empty_like(w)
        for i in range(3):
            stretch+=xi[i]*xi[j]*g.inv(1j*g.k[j]*v[i])
            dw[i]=g.inv(1j*g.k[j]*wh[i])
            radial+=xi[i]*dw[i]
        transport+=u[j]*radial
        radial2+=radial**2
        for i in range(3):
            grad2+=dw[i]**2
            dw[i]-=xi[i]*radial
            geom+=dw[i]**2
        del dw,radial
    idx=np.unravel_index(np.argmax(r),r.shape)
    # Radial component of the actually retained vorticity RHS, versus raw
    # stretching and transport. This is a grid-sampled projection diagnostic.
    nonlinear=np.empty_like(v)
    for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]:
        nonlinear[i]=g.F(u[j]*w[k]-u[k]*w[j])
    g.project(nonlinear)
    rhsrad=np.zeros_like(r)
    for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]:
        rhsrad+=xi[i]*g.inv(1j*(g.k[j]*nonlinear[k]-g.k[k]*nonlinear[j]))
    del nonlinear
    correction=rhsrad-r*stretch+transport
    a=float(stretch[idx]); d=float(nu*geom[idx]/r[idx]**2)
    diff=float(nu*sum(xi[i][idx]*g.inv(-g.k2*wh[i])[idx] for i in range(3))/r[idx])
    out=dict(omega_peak=peak,peak_stretch=a,peak_direction_damping=d,
             peak_effective=a-d,peak_radial_diffusion=diff+d,
             peak_projection_rate=float(correction[idx]/r[idx]),
             peak_projected_material_log_rate=float(a+diff+correction[idx]/r[idx]),
             gradient_split_relative=float(np.max(abs(grad2-radial2-geom))/max(1.,grad2.max())))
    for floor in FLOORS:
        valid=r>=floor*peak
        rv=r[valid]
        damp=nu*geom[valid]/rv**2
        eff=stretch[valid]-damp
        pr=correction[valid]/rv
        key='f'+str(int(-np.log10(floor)))
        out.update({key+'_A':float(max(0.,eff.max())),
                    key+'_A_projected':float(max(0.,(eff+pr).max())),
                    key+'_projection_rate_max':float(np.max(abs(pr))),
                    key+'_positive_fraction':float(np.mean(eff>0)),
                    key+'_support_fraction':float(np.mean(valid)),
                    key+'_geometry_integrated':float(nu*np.sum(geom[valid],dtype=np.float64)/r.size)})
    if not all(np.isfinite(x) for x in out.values()): raise ValueError("nonfinite metrics")
    if out['gradient_split_relative']>1e-10: raise ValueError("gradient split")
    return out

def selftest():
    g=Grid(24,'f64',1)
    x,y,z=np.meshgrid(*[2*np.pi*np.arange(24)/24]*3,indexing='ij')
    for u,expected in [(np.array([np.sin(z),np.cos(z),0*z]),.01),
                       (np.array([np.sin(y),0*y,0*y]),0.)]:
        m=metrics(g,g.project(g.F(u)),.01)
        assert abs(m['peak_direction_damping']-expected)<1e-10,m
        assert abs(m['peak_stretch'])<1e-10,m
        assert abs(m['peak_projection_rate'])<1e-10,m
        assert m['f2_A']<1e-10,m
    print('GEOMETRY02_SELFTEST_PASS',flush=True)

def initial(path):
    # Identical random trigonometric polynomial, seed, amplitude and
    # normalization as CAPTURE06/GEOMETRY01. All input modes fit N=24.
    n=24; g=Grid(n,'f64',1); rng=np.random.default_rng(17)
    x,y,z=np.meshgrid(*[2*np.pi*np.arange(n)/n]*3,indexing='ij')
    u=np.zeros((3,n,n,n))
    for _ in range(32):
        m=rng.integers(-3,4,3); phase=rng.uniform(0,2*np.pi); amp=rng.normal(size=3)
        if np.any(m): u+=amp[:,None,None,None]*np.cos(m[0]*x+m[1]*y+m[2]*z+phase)
    v=g.project(g.F(u)); v*=2/np.sqrt(g.sum(g.amp(v)))
    E=g.sum(g.amp(v))/2; Z=g.sum(g.k2*g.amp(v))/2
    assert abs(E-2)<1e-12 and abs(Z-23.176236798603654)<1e-10,(E,Z)
    np.savez(path,v=v,n=n)
    print('MATCHED_INITIAL',json.dumps(dict(E=E,Z=Z,seed=17,sha256=fingerprint(v))),flush=True)

def dump(path,result):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(result,indent=2,allow_nan=False))
    print('GEOMETRY02_RESULT '+json.dumps(result,allow_nan=False),flush=True)

def snapshot(folder,out,workers):
    # No time stepping. Validate the checkpoint against its saved trace.
    trace=json.loads((folder/'trace.json').read_text())
    with np.load(folder/'checkpoint.npz',allow_pickle=False) as f:
        n=int(f['n']); t=float(f['t']); nu=float(f['nu']); v=f['v']
    with np.load(folder/'initial.npz',allow_pickle=False) as f:
        ih=fingerprint(f['v'])
    if ih!=trace['initial_sha256'] or n!=trace['n'] or t!=trace['t'] or nu!=trace['nu']:
        raise ValueError("archive metadata mismatch")
    if trace.get('field_sha256') and fingerprint(v)!=trace['field_sha256']:
        raise ValueError("checkpoint checksum mismatch")
    g=Grid(n,'f64',workers)
    if v.shape!=(3,*g.k2.shape) or not np.isfinite(v).all() or np.any(v[:,~g.mask]):
        raise ValueError("invalid archived Fourier field")
    source_precision=str(v.dtype)
    v=v.astype(g.comp,copy=False)
    E=g.sum(g.amp(v))/2; Z=g.sum(g.k2*g.amp(v))/2
    last=trace['rows'][-1]
    if not np.allclose([E,2*Z],[last['E'],last['G']],rtol=3e-5,atol=1e-12):
        raise ValueError("archived E/G mismatch")
    result=dict(scope='ARCHIVED_SNAPSHOT_ONLY',n=n,t=t,nu=nu,source_precision=source_precision,
                initial_sha256=ih,E=E,Z=Z,geometry=metrics(g,v,nu),
                archived_trace_omega_max=max(r['omega_max'] for r in trace['rows']),
                archived_trace_tail_max=max(r['tailG_near_cut'] for r in trace['rows']),
                regularity_R3='OPEN',universal_bound='UNKNOWN',
                note='No DNS evolution, no geometry time integral inferred from a single snapshot. Different initial data from GEOMETRY01.')
    dump(out,result)

def evolve(a):
    selftest()
    source=a.out.parent/('geometry02-initial-'+str(a.n)+'.npz')
    source.parent.mkdir(parents=True,exist_ok=True)
    initial(source)
    old=Grid.diag
    def diag(g,v,t,nu):
        row=old(g,v,t,nu); row['geometry']=metrics(g,v,nu)
        return row
    Grid.diag=diag
    try:
        # Fixed physical initial data, same viscosity and target as GEOMETRY01.
        # Adaptive CFL and viscous caps; checkpoint on time budget exhaustion.
        r=run(SimpleNamespace(n=a.n,precision='f64',nu=.005,cfl=.125,T=2.,
                              workers=a.workers,minutes=a.minutes,initial=source,
                              resume=None,out=a.out))
    finally: Grid.diag=old
    rows=r['rows']; times=np.array([q['t'] for q in rows])
    peak=max(rows,key=lambda q:q['omega_max']); final=rows[-1]
    keys=[key for key in rows[0]['geometry'] if key.endswith('_A') or key.endswith('_A_projected')]
    doses={key:float(np.trapezoid([q['geometry'][key] for q in rows],times)) for key in keys}
    records=[]; threshold=rows[0]['omega_max']*2**.25
    for p,q in zip(rows,rows[1:]):
        while q['omega_max']>=threshold:
            records.append(dict(index=len(records)+1,threshold=threshold,t_left=p['t'],t_right=q['t'],
                                E=q['E'],Z=q['G']/2,geometry=q['geometry']))
            threshold*=2**.25
    dump(a.out/'geometry02_report.json',dict(scope='SAMPLED_ONLY',status=r['status'],
         n=a.n,nu=.005,T_observed=r['t'],initial_sha256=r['initial_sha256'],
         peak=peak,final=final,dose=doses,omega_quarter_octave_records=records,
         max_tail=max(q['tailG_near_cut'] for q in rows),energy_balance=r['energy_balance_relative'],
         regularity_R3='OPEN',universal_bound='UNKNOWN',
         note='Diagnostics at saved time nodes (~0.01), not all RK4 stages; compare matched nodes and refine further if needed.'))
    if r['status']!='COMPLETED': raise SystemExit(2)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--snapshot',type=Path);p.add_argument('--out',type=Path)
    p.add_argument('--n',type=int,choices=[128,192],default=128)
    p.add_argument('--workers',type=int,default=2)
    p.add_argument('--minutes',type=float,default=310)
    p.add_argument('--selftest',action='store_true')
    a=p.parse_args()
    if a.selftest: selftest()
    elif a.snapshot: snapshot(a.snapshot,a.out,a.workers)
    else: evolve(a)
