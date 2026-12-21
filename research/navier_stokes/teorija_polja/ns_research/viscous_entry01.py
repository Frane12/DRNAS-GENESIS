"""VISCOUS-ENTRY01. Audit existing CAPTURE output; no new solver."""
import argparse
import csv
from fractions import Fraction
import json
from pathlib import Path
import sys
import time
import numpy as np
import active_g_audit as active

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[3]

def emit(path, obj):
    text=json.dumps(obj,allow_nan=False)
    path.write_text(text+"\n")
    print("VISCOUS_ENTRY01",text,flush=True)

def dns(out,spec):
    sys.path.insert(0,str(HERE/'engine'))
    import capture_run as cap
    import scale_budget
    orig=scale_budget.ScaleCapture
    geometry=[]
    terminal=[]
    class EntryObserver(orig):
        def observe(self,row,a,u,w,sw,lap,k,mask,q,dt,nu):
            super().observe(row,a,u,w,sw,lap,k,mask,q,dt,nu)
            w2=np.sum(w*w,axis=0)
            geometry.append((float(np.mean(w2*w2)/(np.mean(w2)**2)),float(row['geom_D']/row['D'])))
            if abs(row['t']-spec['T'])<1e-10:
                terminal.append((a.copy(),k.copy(),mask.copy()))
    scale_budget.ScaleCapture=EntryObserver
    try:
        cap.compute(out/'trajectory',spec)
    finally:
        scale_budget.ScaleCapture=orig
    folder=out/'trajectory'
    audit,_=active.one(folder)
    (out/'signed-active-audit.json').write_text(json.dumps(audit,allow_nan=False)+"\n")
    with (folder/'history.csv').open() as f:
        rows=[{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]
    scales=[json.loads(line) for line in (folder/'scale_stream.jsonl').read_text().splitlines()]
    def col(k):return np.array([r[k] for r in rows])
    t,Z,B,D=map(col,('t','Z','P','D')) # CAPTURE P = stretching, CAPTURE D = nu*palinstrophy
    F=B-D; R=B/D
    Rdot=(col('Pdot')-R*col('Ddot'))/D
    def pref(y): return np.r_[0,np.cumsum(np.diff(t)*(y[:-1]+y[1:])/2)]
    excess=pref(F)
    K,geom=np.array(geometry).T
    if len(K)!=len(t) or len(scales)!=len(t): raise ValueError('observer mismatch')
    bands=sorted(scales[0]['bands'],key=int)
    flux={k:float(pref(np.array([r['bands'][k]['PiZ'] for r in scales]))[-1]) for k in bands}
    links=np.flatnonzero((F[:-1]>0)&(F[1:]<=0))
    crossings=[float(t[i]+(t[i+1]-t[i])*F[i]/(F[i]-F[i+1])) for i in links]
    last_bad=np.flatnonzero(F>0)
    suffix_i=int(last_bad[-1]+1) if len(last_bad) else 0
    pre_i=min(len(t)-1,suffix_i)
    geom_i=int(np.argmax(K[:pre_i+1]))
    from fractions import Fraction as Q
    sys.path.insert(0,str(ROOT/'runtime/core'))
    from integration import ns62 as h, ns_fourier as ns
    a,k,mask=terminal[0]
    state={}
    nu=Q(str(spec['nu']))
    for i,j,l in np.argwhere(mask):
        wave=tuple(map(int,k[:,i,j,l]))
        if wave<=ns.ZERO:continue
        for ph,vec in enumerate((a[:,i,j,l].real,-a[:,i,j,l].imag)):
            v=tuple(Q(float(x))/nu for x in vec)
            if any(v):state[wave,ph]=v
    ref=h.renewal_round(state,12)
    m,g=h.renewal_tail(ref)
    hypothetical=Q(1,5000)
    tail=h.renewal_choose(hypothetical,Q(0),None,m,g)
    with (out/'entry-trace.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['t','Z','B','nuP','R','Rdot','signed_excess_prefix','Z2_prefix','K','directional_dissipation_share','spectral_warning'])
        w.writerows(zip(t,Z,B,D,R,Rdot,excess,pref(Z**2),K,geom,[r['warning'] for r in scales]))
    emit(out/'result.json',dict(scope='SAMPLED_PERIODIC_DNS_NOT_CERTIFIED',spec=spec,
        quality=audit['status'],max_tail=audit['max_tail'],signed_excess_end=float(excess[-1]),
        max_excess_prefix=float(max(excess)),max_Z_budget_quadrature_error=float(max(abs(Z-Z[0]-excess))),
        integral_Z2_sampled=float(pref(Z**2)[-1]),R_initial=float(R[0]),R_max=float(max(R)),
        downcrossings=crossings,sampled_viscous_suffix_t=float(t[suffix_i]) if suffix_i<len(t) else None,
        max_Z_before_sampled_suffix_over_initial=float(max(Z[:pre_i+1])/Z[0]),
        max_K_before_sampled_suffix=float(K[geom_i]),t_K_before_sampled_suffix=float(t[geom_i]),
        max_K_all=float(max(K)),max_directional_dissipation_share=float(max(geom)),
        signed_spectral_Z_transfer_integrals=flux,
        pressure_viscosity_alignment=audit.get('pressure_viscosity_alignment'),
        terminal_reference_heat_screen=dict(normalized_hypothetical_H1_error=str(hypothetical),
            true_DNS_to_PDE_error='UNKNOWN',certificate_if_assumption_holds=tail),
        invariant_entry='NOT_CERTIFIED_BY_DNS',uniform_Z2_bound='OPEN'))

def exact(out,case,scale):
    sys.path.insert(0,str(ROOT/'research/challenges'))
    from copy import deepcopy
    import irs22_continuous_bridge as b
    from integration import ns62_audit
    tasks=json.loads((ROOT/'research/challenges/DRNAS_IRS_18_ADAPTIVE_SPECTRUM.json').read_text())['task']['tasks']
    task=deepcopy(tasks[case]); scale=Fraction(scale)
    for mode in task['modes']:mode['amplitude']=[str(Fraction(v)*scale) for v in mode['amplitude']]
    nu,_,w=b.ns.parse(task)
    diag=b.ns.diagnostics(w,b.ns.nonlinear(w,w),nu)
    result=b.run(task,105)
    cert=result['certificate']
    outcome=dict(case=case,scale=str(scale),scope='FIXED_PERIODIC_DATA_ONLY',initial=diag,
        IRS22_attempts=result.get('attempts'),regularity_all_data='OPEN')
    if cert is not None:
        if not b.replay(task,cert):raise ArithmeticError('IRS22 replay failed')
        outcome.update(status='EXACT_IRS22_REPLAYED',certificate=cert)
    else:
        task['method']='renewal_bootstrap'
        end=time.monotonic()+70
        def check():
            if time.monotonic()>end:raise TimeoutError()
        cert,attempts=b.h.renewal_search(task,w,check)
        replay=cert is not None and ns62_audit.audit_renewal(task,cert)
        outcome.update(status='EXACT_RENEWAL_REPLAYED' if replay else 'UNKNOWN',
            renewal_attempts=attempts,certificate=cert if replay else None)
    emit(out/'result.json',outcome)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--out',required=True,type=Path)
    p.add_argument('--spec')
    p.add_argument('--exact-case',type=int)
    p.add_argument('--scale',default='1')
    a=p.parse_args()
    if (a.spec is None)==(a.exact_case is None):p.error('choose exactly one route')
    a.out.mkdir(parents=True,exist_ok=False)
    if a.spec is not None:dns(a.out,json.loads(a.spec))
    else:exact(a.out,a.exact_case,a.scale)
