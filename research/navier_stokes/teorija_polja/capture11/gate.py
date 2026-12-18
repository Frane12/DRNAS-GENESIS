"""CAPTURE11: resolution gate and geometric production efficiency on CAPTURE10 archives."""
import argparse,csv,json,math
from pathlib import Path

def analyze(folder,gate):
    s=json.loads((folder/'summary.json').read_text())
    assert s['capture_version']==10
    nu=s['nu']
    with (folder/'history.csv').open() as f:
        rows=[{k:float(v) if v!='' else None for k,v in row.items()} for row in csv.DictReader(f)]
    out=dict(case=s['case'],n=s['n'],nu=nu,seed=s['seed'],T=s['T'],dt=s['dt'],
             Zmax=s['Zmax'],gate=gate,status='RESEARCH_ONLY',series={})
    # Algebraic Young bound: H <= (27/64) eta^4 Z / nu^3.
    positive=[]; max_violation=0.
    for a in rows:
        Z=a['Z'];D=a['D'];P=a['P']
        eta=max(P,0.)/((2*Z)**.75*(D/nu)**.75) if D>0 and Z>0 else 0.
        h=(P-D)/(2*Z**2); K=eta**4*Z
        ub=27*K/(64*nu**3)
        max_violation=max(max_violation,h-ub)
        if h>0:positive.append((a['t'],eta,K,h,ub))
    out['young_bound_violation']=max_violation
    assert max_violation<1e-10
    out['max_eta4_Z_positive_H']=max([0.]+[p[2] for p in positive])
    out['max_eta_positive_H']=max([0.]+[p[1] for p in positive])
    out['positive_H_samples']=len(positive)
    for name,v in s['series'].items():
        records=[]
        for e in v['records']:
            st=e['stretch']; f=e['Pdot_full']; g=e['Pdot_galerkin']; o=e['omitted_Pdot']
            ratio=e['projection_fraction']
            p=e['pressure'];vis=e['visc']
            records.append(dict(index=e['index'],Z_start=e['Z_start'],Z_end=e['Z_end'],
                full=f,galerkin=g,omitted=o,defect_fraction=ratio,
                gate_pass=ratio is not None and ratio<=gate,
                sign_reversal=f*g<0,pressure_over_stretch=p/st if st>0 else None,
                viscosity_over_stretch=vis/st if st>0 else None,
                cancellation_full=-(p+vis)/st if st>0 else None))
        out['series'][name]=dict(count=len(records),gate_pass=sum(e['gate_pass'] for e in records),
                                  sign_reversals=sum(e['sign_reversal'] for e in records),records=records)
    (folder/'resolution_gate.json').write_text(json.dumps(out,indent=2,allow_nan=False))
    return out

def main():
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);p.add_argument('--gate',type=float,default=.05);a=p.parse_args()
    outputs=[]
    for f in sorted(a.root.glob('capture10-*')):
        if (f/'summary.json').is_file() and (f/'history.csv').is_file():
            o=analyze(f,a.gate);outputs.append(o)
            print(json.dumps({**{k:v for k,v in o.items() if k!='series'},'doubling':o['series']['doubling'],
                 'quarter_octave_gate':{k:v for k,v in o['series']['quarter_octave'].items() if k!='records'}}),flush=True)
    assert outputs
    (a.root/'gate_summary.json').write_text(json.dumps(outputs,indent=2,allow_nan=False))
    print('Processed',len(outputs),'available CAPTURE10 histories. Gate is a screening threshold, not a proof of convergence.')
if __name__=='__main__':main()
