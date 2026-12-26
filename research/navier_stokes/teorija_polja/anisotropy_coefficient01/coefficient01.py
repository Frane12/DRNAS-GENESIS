"""Recover the signed r^2 pressure coefficient from existing shell archives.

The Taylor error bounds concern exact arithmetic on the retained Fourier
polynomial. Floating-point shell values and time quadratures are not
interval certificates. No new Navier-Stokes evolution.
"""
import argparse
import json
import math
import sys
from pathlib import Path
import numpy as np
from scipy.special import spherical_jn
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'ns_research'/'engine'))
from capture_run import analyse
from common import require, save

RADII=1.5*2.**(-np.arange(13))
DELTA=.75

def prefix(t,v):
    return np.r_[0.,np.cumsum(np.diff(t)*(v[:-1]+v[1:])/2)]

def coefficient(tails,h2,kmax):
    # J(r)/r^2 = C + D*r^2 + O(H6*r^4/2160).
    # Three nested estimates: use last two for Richardson, third for audit.
    r=RADII[-2]
    c0=tails[:,-1]/RADII[-1]**2
    c1=tails[:,-2]/r**2
    c2=tails[:,-3]/RADII[-3]**2
    c=(4*c0-c1)/3
    coarse=(4*c1-c2)/3
    # H6 <= kmax^4 * sum |k|^2 |s_hat|. Weight W<=1.
    err=r**4*kmax**4*h2/5184
    coarse_err=(2*r)**4*kmax**4*h2/5184
    return c,coarse,err,coarse_err

def selftest():
    # For s=cos(x), xi=e1, J=-2*g(r), C=-1/15.
    r=RADII
    g=r*r*(1/30-r*r*(1/840-r*r*(1/45360-r*r/3991680)))
    # Use exact Bessel for outer balls; power series avoids cancellation.
    g=np.where(r<.1,g,1/3-spherical_jn(1,r)/r)
    c,coarse,e,ec=coefficient((-2*g)[None,:],np.ones(1),1.)
    require(abs(c[0]+1/15)<=e[0]+1e-14,'single-mode coefficient')
    require(abs(c[0]-coarse[0])<=e[0]+ec[0]+1e-14,'nested Richardson')
    print('ANISOTROPY_COEFFICIENT01_SELFTEST_PASS',flush=True)

def recover(folder):
    spec=json.loads((folder/'spec.json').read_text())
    native=analyse(folder)
    rows=[json.loads(line) for line in (folder/'anisotropy01_stream.jsonl').read_text().splitlines() if line.strip()]
    require(len(rows)==spec['steps']+1,'truncated archive')
    t=np.array([r['t'] for r in rows],float)
    require(abs(t[0])<1e-12 and abs(t[-1]-spec['T'])<1e-10 and np.all(np.diff(t)>0),'time mismatch')
    from fractions import Fraction
    nu=float(Fraction(spec['nu']))
    n=spec['n']
    kmax=math.sqrt(3)*(math.ceil(n/3)-1)
    Z=np.array([r['Z_physical'] for r in rows])
    R=np.array([r['record'] for r in rows])
    M=np.array([r['omega'] for r in rows])
    require(np.isfinite(np.r_[Z,R,M]).all() and min(Z)>0 and min(R)>0,'invalid record clock')
    require(np.allclose(R,np.maximum.accumulate(M),rtol=1e-12,atol=1e-12),'record mismatch')
    rnu=np.minimum(np.sqrt(nu/R),DELTA)
    dx=2*np.pi/n
    result=dict(scope='ARCHIVED_RETAINED_FIELD_ONLY',regularity_R3='OPEN',
                universal_bound='UNKNOWN',native=native,grid_spacing=dx,
                retained_kmax_upper=kmax,smallest_radius=float(RADII[-1]),variants={})
    for key in rows[0]['variants']:
        a=[r['variants'][key] for r in rows]
        def arr(k):return np.array([v[k] for v in a],float)
        L=arr('record_L'); B=1+L*L
        H2=arr('retained_source_hessian_upper')
        require(min(H2)>=0 and min(L)>=-1e-12,'invalid Hessian or record')
        require(max(arr('shell_reconstruction_error'))<1e-9 and max(arr('shell_bound_error'))<1e-10,'original shell audit')
        shell=np.array([[v[f'shell_{i:02d}_signed'] for i in range(12)]+[v['shell_core_signed']] for v in a])
        require(np.isfinite(shell).all() and np.isfinite(H2).all(),'nonfinite shell data')
        tails=np.cumsum(shell[:,::-1],axis=1)[:,::-1]
        c,coarse,e,ec=coefficient(tails,H2,kmax)
        # Numerical slack is reported separately. It is not a rigorous
        # floating-point error certificate.
        diff=abs(c-coarse)
        empirical_slack=np.maximum(diff-e-ec,0)
        analytic_c_bound=H2/15
        bound_excess=np.maximum(abs(c)-e-analytic_c_bound,0)
        cn=c/B
        moving_leading=rnu*rnu*cn
        # For a moving radius the omitted fourth-order remainder may be
        # large. H4 <= kmax^2 H2 on this retained field only.
        moving_remainder=(rnu**2*e+rnu**4*kmax*kmax*H2/48)/B
        moving_upper=moving_leading+moving_remainder
        viscosity=arr('active_visc_net')/B
        ratio=DELTA**3*np.maximum(moving_leading,0)/Z
        def stats(v):
            p=prefix(t,v)
            return dict(signed_integral=float(p[-1]),max_signed_prefix=float(p.max()),
                        absolute_integral=float(prefix(t,abs(v))[-1]),
                        positive_integral=float(prefix(t,np.maximum(v,0))[-1]),
                        negative_integral=float(prefix(t,np.maximum(-v,0))[-1]))
        result['variants'][key]=dict(coefficient=stats(cn),coefficient_error_integral=stats(e/B),
            peak_abs_coefficient=float(max(abs(cn))),max_nested_difference=float(max(diff)),
            max_nested_relative_difference=float(max(diff/(1+abs(c)))),
            max_nested_error_excess=float(max(empirical_slack)),
            max_coefficient_bound_excess=float(max(bound_excess)),
            moving_viscous_leading=stats(moving_leading),moving_taylor_remainder_bound=stats(moving_remainder),
            moving_inner_signed_upper=stats(moving_upper),
            moving_inner_plus_viscosity_upper=stats(moving_upper+viscosity),
            weighted_strain_viscosity=stats(viscosity),
            max_empirical_leading_to_enstrophy=float(max(ratio)),
            final_empirical_leading_to_enstrophy=float(ratio[-1]),
            min_rnu_over_dx=float(min(rnu/dx)),max_rnu_over_dx=float(max(rnu/dx)),
            min_rnu_kmax=float(min(rnu*kmax)),max_rnu_kmax=float(max(rnu*kmax)),
            normalized_hessian_bound=stats(H2/B),
            warning='Taylor bounds apply only to retained polynomial; no interval arithmetic or certified continuum time integrals. Leading term is not the actual moving-ball pressure when the remainder is appreciable.')
    return result

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--input',type=Path);p.add_argument('--out',type=Path)
    p.add_argument('--selftest',action='store_true')
    a=p.parse_args();selftest()
    if a.selftest:return
    require(a.input is not None and a.out is not None,'input/output required')
    result=recover(a.input)
    a.out.parent.mkdir(parents=True,exist_ok=True)
    save(a.out,result)
    print('ANISOTROPY_COEFFICIENT01_RESULT '+json.dumps(result,allow_nan=False),flush=True)

if __name__=='__main__':main()
