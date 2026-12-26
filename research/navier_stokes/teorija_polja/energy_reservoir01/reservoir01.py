"""Test a nonnegative enstrophy reservoir on archived LOCAL-BUDGET01 rows.
No evolution, no fitted universal constants, no continuum certification.
"""
import argparse,json,math
from pathlib import Path
from fractions import Fraction
import numpy as np

VOL=(2*np.pi)**3
DELTA=.75
KAPPAS=(0.,.25,1.,4.)
THETAS=(0.,.5)

def need(x,msg):
    if not x: raise ValueError(msg)

def cum(t,x):
    return np.r_[0.,np.cumsum(np.diff(t)*(x[1:]+x[:-1])/2)]

def analyse(folder):
    spec=json.loads((folder/'spec.json').read_text())
    report=json.loads((folder/'local_budget01_report.json').read_text())
    rows=[json.loads(line) for line in (folder/'local_budget01_stream.jsonl').read_text().splitlines() if line.strip()]
    need(len(rows)==spec['steps']+1==report['samples'],'incomplete archive')
    t=np.array([r['t'] for r in rows],float)
    need(abs(t[0])<1e-12 and abs(t[-1]-spec['T'])<1e-10 and np.all(np.diff(t)>0),'time mismatch')
    need(report['native']['case']==spec['case'] and report['native']['n']==spec['n'],'metadata mismatch')
    Z=np.array([r['Z_physical'] for r in rows],float)
    E=VOL*np.array([r['E'] for r in rows],float)
    R=np.array([r['record'] for r in rows],float)
    M=np.array([r['omega'] for r in rows],float)
    need(np.isfinite(np.r_[Z,E,R,M]).all() and min(Z)>0 and min(R)>0 and min(E)>=0,'invalid energy')
    need(np.allclose(R,np.maximum.accumulate(M),rtol=1e-12,atol=1e-12),'record mismatch')
    nu=float(Fraction(spec['nu']))
    tau=cum(t,Z)
    tau_budget=E[0]/(2*nu)
    energy_error=float(max(abs(E-E[0]+2*nu*tau))/E[0])
    result=dict(scope='ARCHIVE_SCREEN_ONLY',universal_bound='UNKNOWN',regularity_R3='OPEN',
        case=spec['case'],n=spec['n'],steps=spec['steps'],T=spec['T'],nu=nu,
        max_tail=report['max_tail'],warnings=report['warning'],energy_balance_error=energy_error,
        energy_clock=float(tau[-1]),energy_clock_budget=float(tau_budget),variants={})
    for key in rows[0]['variants']:
        a=[r['variants'][key] for r in rows]
        def arr(k):return np.array([v[k] for v in a],float)
        L=arr('record_L'); ell=arr('record_ell'); A=arr('A')
        eps=a[0]['eps_fraction']*M[0]
        Re=np.sqrt(R*R+eps*eps)
        B=1+L*L
        need(np.allclose(L,np.log(Re/Re[0]),rtol=1e-10,atol=1e-12),'clock mismatch')
        need(min(A)>=0 and min(ell)>=0,'negative clock')
        # exact endpoint difference, no numerical differentiation of reservoir
        phi0=Z/(DELTA**3*Re*B)
        F=arr('d0p75_local_signed')/B
        D=ell*ell/B+2*A*L*ell/B**2
        J=cum(t,F); paid=cum(t,D)
        node=np.r_[0.,np.cumsum(np.diff(np.arcsinh(L))**2/np.diff(t))]
        # Keep sampled Galerkin projection / transport separate from physical source.
        err=arr('active_projection')/B+arr('active_transport')/B
        Ierr=cum(t,err)
        results=[]
        for k in KAPPAS:
            for theta in THETAS:
                net=J+k*(phi0-phi0[0])-theta*paid
                conservative=J+k*(phi0-phi0[0])-theta*node
                # C has units length^-3; report delta^3 C for comparison.
                c=max(0.,float(max(net[1:]/tau[1:])))
                cn=max(0.,float(max(conservative[1:]/tau[1:])))
                split=len(t)//2
                train=max(0.,float(max(conservative[1:split+1]/tau[1:split+1])))
                hold=conservative[split+1:]-train*tau[split+1:]
                cfar=1/(math.pi*DELTA**3)
                # Illustrative initial budget using empirical C and R3 far constant.
                # This is not a periodic-image bound or a theorem.
                initial=A[0]+k*phi0[0]+(cn+cfar)*tau_budget
                results.append(dict(kappa=k,theta=theta,
                    reservoir_initial=float(k*phi0[0]),reservoir_final=float(k*phi0[-1]),
                    normalized_empirical_C=DELTA**3*c,
                    normalized_conservative_node_C=DELTA**3*cn,
                    normalized_first_half_C=DELTA**3*train,
                    second_half_max_excess=float(max(0.,max(hold,default=0.))),
                    final_signed_net=float(net[-1]),
                    max_signed_net_prefix=float(max(net)),
                    initial_budget_proxy=float(initial/(1-theta)),
                    note='Empirical finite-prefix coefficient, not an a priori constant. Node-cost bound applies to record interpolation; all source integrals are sampled quadratures.'))
        result['variants'][key]=dict(local_signed_integral=float(J[-1]),
            normalized_record_damping=float(paid[-1]),node_record_lower=float(node[-1]),
            reservoir_unit_initial=float(phi0[0]),reservoir_unit_final=float(phi0[-1]),
            projection_transport_signed_integral=float(Ierr[-1]),candidates=results)
    return result

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--input',required=True,type=Path)
    p.add_argument('--out',required=True,type=Path)
    a=p.parse_args()
    result=analyse(a.input)
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(result,indent=2,allow_nan=False))
    print('ENERGY_RESERVOIR01_RESULT '+json.dumps(result,allow_nan=False),flush=True)

if __name__=='__main__':main()
