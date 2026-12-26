"""LOCAL-BUDGET02: signed cumulative continuation ledger from archived DNS.
No evolution, no extrapolated or certified continuum bounds.
"""
import argparse
import json
import math
from pathlib import Path
import numpy as np

VOL=(2*np.pi)**3
RADII=('d0p75','d1p5')

def require(ok,msg):
    if not ok: raise ValueError(msg)

def load(path):
    return json.loads(path.read_text())

def cumulative(t,v):
    return np.r_[0.,np.cumsum(np.diff(t)*(v[:-1]+v[1:])/2)]

def ledger(A,L,ell,Adot,alpha,extra,local,far,proj,transport):
    B=1+L*L
    H=(A-ell)*((1-alpha)*A+ell)
    Y=A/B
    cross=2*A*L*ell/B**2
    # Algebraic identity at the selected grid maximizer, with signed transport
    # and projection retained. H need not be nonnegative at a grid node.
    src=local+far+proj+transport
    lhs=Adot+ell*ell+H+extra
    err=float(np.max(abs(lhs-src)/(1+abs(lhs)+abs(src))))
    terms=dict(local=local/B,far=far/B,projection=proj/B,transport=transport/B,
               record_cost=ell**2/B,record_cross=cross,
               record_slack=H/B,extra_damping=extra/B,
               record_slack_negative=np.maximum(-H,0)/B)
    return Y,terms,err

def selftest():
    rng=np.random.default_rng(128)
    A=rng.uniform(0,20,500); L=rng.uniform(0,8,500)
    ell=A*rng.uniform(0,1,500); Adot=rng.normal(size=500)
    extra=rng.uniform(0,2,500); alpha=.75
    H=(A-ell)*((1-alpha)*A+ell)
    source=Adot+ell**2+H+extra
    Y,terms,err=ledger(A,L,ell,Adot,alpha,extra,source,np.zeros_like(A),np.zeros_like(A),np.zeros_like(A))
    require(err<1e-14 and min(H)>=0,'continuum algebra')
    # Nonnegative normalized Cauchy cost on every interval.
    t=np.linspace(0,2,101); L=t*t
    node=np.diff(np.arcsinh(L))**2/np.diff(t)
    integral=np.trapezoid((2*t)**2/(1+L*L),t)
    require(node.sum()<=integral+1e-5,'record lower cost')
    print('LOCAL_BUDGET02_SELFTEST_PASS',flush=True)

def analyse(folder):
    spec=load(folder/'spec.json')
    report=load(folder/'local_budget01_report.json')
    rows=[json.loads(line) for line in (folder/'local_budget01_stream.jsonl').read_text().splitlines() if line.strip()]
    require(len(rows)==spec['steps']+1==report['samples'],'incomplete trajectory')
    t=np.array([r['t'] for r in rows],float)
    require(t[0]==0 and abs(t[-1]-spec['T'])<1e-10 and np.all(np.diff(t)>0),'time mismatch')
    require(report['native']['case']==spec['case'] and report['native']['n']==spec['n'],'case mismatch')
    from fractions import Fraction
    nu=float(Fraction(spec['nu']))
    E=np.array([r['E'] for r in rows])*VOL
    Z=np.array([r['Z_physical'] for r in rows])
    R=np.array([r['record'] for r in rows])
    M=np.array([r['omega'] for r in rows])
    require(np.isfinite(np.r_[E,Z,R,M,t]).all() and np.min(Z)>0 and np.all(np.diff(R)>=0),'invalid energy or record')
    require(np.allclose(R,np.maximum.accumulate(M),rtol=1e-12,atol=1e-12),'record mismatch')
    tau=cumulative(t,Z)
    paid=(E[0]-E)/(2*nu)
    energy_error=float(np.max(abs(E-E[0]+2*nu*tau))/E[0])
    result=dict(scope='ARCHIVED_SAMPLES_ONLY',regularity_R3='OPEN',universal_bound='UNKNOWN',
                case=spec['case'],n=spec['n'],steps=spec['steps'],T=t[-1],nu=nu,
                source_warning=report['warning'],max_tail=report['max_tail'],
                E0_physical=E[0],E_end_physical=E[-1],energy_clock=tau[-1],
                energy_clock_limit=E[0]/(2*nu),energy_balance_relative=energy_error,
                variants={})
    for key in rows[0]['variants']:
        a=[r['variants'][key] for r in rows]
        def arr(k):return np.array([v[k] for v in a],float)
        alpha=a[0]['alpha']; eps=a[0]['eps_fraction']*M[0]
        A=arr('A'); L=arr('record_L'); ell=arr('record_ell'); Adot=arr('A_right_rate')
        require(np.isfinite(np.r_[A,L,ell,Adot]).all() and min(A)>=0 and min(ell)>=0,'invalid clock')
        require(np.allclose(L,.5*np.log((R*R+eps*eps)/(R[0]*R[0]+eps*eps)),rtol=1e-10,atol=1e-12),'L mismatch')
        extra=-arr('active_extra_damping')
        proj=arr('active_projection'); transport=arr('active_transport')
        B=1+L*L
        # Exact lower cost for any absolutely continuous record interpolating
        # these sampled record nodes; independent of sampled derivative quadrature.
        asinh=np.arcsinh(L)
        node_cost=np.r_[0.,np.cumsum(np.diff(asinh)**2/np.diff(t))]
        l_defect=float(np.max(abs(L-L[0]-cumulative(t,ell))))
        variants={}
        for tag in RADII:
            loc=arr(tag+'_local_signed'); far=arr(tag+'_far_signed')
            iso=arr(tag+'_isotropic_signed'); aniso=arr(tag+'_anisotropic_signed')
            geom=arr('active_alignment'); visc=arr('active_visc_net')
            Y,terms,err=ledger(A,L,ell,Adot,alpha,extra,loc,far,proj,transport)
            require(err<1e-9,'pointwise record ledger')
            decomp=iso+aniso+geom+visc
            spliterr=float(np.max(abs(loc-decomp)/(1+abs(loc)+abs(decomp))))
            require(spliterr<1e-9,'signed source decomposition')
            terms.update(isotropic=iso/B,anisotropic=aniso/B,geometry=geom/B,viscosity=visc/B)
            require(all(np.isfinite(v).all() for v in terms.values()),'nonfinite source')
            cum={k:cumulative(t,v) for k,v in terms.items()}
            source=cum['local']+cum['far']+cum['projection']+cum['transport']
            spending=cum['record_cost']+cum['record_cross']+cum['record_slack']+cum['extra_damping']
            error=Y-Y[0]+spending-source
            localprefix=cum['local']
            positive=cumulative(t,np.maximum(terms['local'],0))
            negative=cumulative(t,np.maximum(-terms['local'],0))
            # Compare the signed source with consumed enstrophy budget,
            # never infer a universal constant from finite prefixes.
            delta=.75 if tag=='d0p75' else 1.5
            ratio=delta**3*localprefix[1:]/tau[1:]
            records=[]
            for rec in report['variants'][key]['records']:
                tr=rec['t']; interp=lambda v:float(np.interp(tr,t,v))
                records.append(dict(n=rec['n'],t=tr,L=rec['L'],
                    signed_normalized_local_prefix=interp(localprefix),
                    positive_normalized_local_prefix=interp(positive),
                    normalized_anisotropic_prefix=interp(cum['anisotropic']),
                    record_cross_prefix=interp(cum['record_cross']),
                    consumed_enstrophy_clock=interp(tau),
                    remaining_energy_fraction=interp(E)/E[0],
                    node_record_cost_lower=interp(node_cost)))
            variants[tag]=dict(delta=delta,signed_local_integral=float(localprefix[-1]),
                max_signed_local_prefix=float(localprefix.max()),positive_local_integral=float(positive[-1]),
                negative_local_integral=float(negative[-1]),
                signed_cancellation_fraction=float(negative[-1]/positive[-1]) if positive[-1]>0 else None,
                max_empirical_prefix_ratio=float(max(0.,ratio.max())),
                empirical_final_ratio=float(ratio[-1]),normalized_terms={k:float(v[-1]) for k,v in cum.items()},
                anisotropic_positive_integral=float(cumulative(t,np.maximum(terms['anisotropic'],0))[-1]),
                anisotropic_negative_integral=float(cumulative(t,np.maximum(-terms['anisotropic'],0))[-1]),
                max_pointwise_ledger_error=err,max_split_error=spliterr,
                max_normalized_quadrature_error=float(np.max(abs(error))),
                node_record_cost_lower=float(node_cost[-1]),
                asinh_record_cost_lower=float(asinh[-1]**2/t[-1]),
                record_clock_quadrature_error=l_defect,records=records)
        result['variants'][key]=variants
    return result

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--input',type=Path);p.add_argument('--out',type=Path)
    p.add_argument('--selftest',action='store_true')
    a=p.parse_args();selftest()
    if a.selftest:return
    require(a.input is not None and a.out is not None,'input/output required')
    result=analyse(a.input)
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(result,indent=2,allow_nan=False))
    print('LOCAL_BUDGET02_RESULT '+json.dumps(result,allow_nan=False),flush=True)

if __name__=='__main__':main()
