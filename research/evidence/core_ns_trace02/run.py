#!/usr/bin/env python3
"""Frozen four-run integration smoke panel, not a regularity benchmark.

Uses the unchanged #296 solver; the new adapter measures GLOBAL P,D separately
from the solver's local peak stretch/diffusion. Outputs go to --out only.
"""
import argparse
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0,str(ROOT/'runtime/core'))
from integration.ns_observables import periodic_snapshot
from integration.ns_trace import digest

SOURCE_SHA = '9625c42cf7aa62ef9d759abfd272bede68d08535d5030c1d2df78aa09fbbc68f'
CASES = [
    dict(family_id='vortex_a',split='train',A=.72,B=.92,AMPLITUDE=2.8,STRAIN=2.,NU=.08),
    dict(family_id='vortex_b',split='holdout',A=.90,B=.75,AMPLITUDE=2.3,STRAIN=1.6,NU=.06),
]
PANEL = dict(grids=[24,32],dt=.01,sample=.02,end=.8,cases=CASES)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True)
    args = p.parse_args()
    args.out.mkdir(parents=True,exist_ok=False)
    source = HERE/'input/core_turn.py'
    if sha(source)!=SOURCE_SHA:
        raise ValueError('upstream source changed')
    spec = importlib.util.spec_from_file_location('frozen_core_turn',source)
    solver = importlib.util.module_from_spec(spec); spec.loader.exec_module(solver)
    frozen = {'panel':PANEL,'panel_sha256':digest(PANEL),'upstream_sha256':SOURCE_SHA,
              'sources':{str(f.relative_to(ROOT)):sha(f) for f in [Path(__file__),
                  ROOT/'runtime/core/integration/ns_trace.py',ROOT/'runtime/core/integration/ns_observables.py',
                  ROOT/'runtime/core/integration/critical_bound.py',ROOT/'runtime/core/integration/enstrophy_audit.py']}}
    (args.out/'frozen.json').write_text(json.dumps(frozen,indent=2)+'\n')
    manifest, summary = [], []
    for config in CASES:
        initial = {k:v for k,v in config.items() if k not in ('split','family_id','NU')}
        for key,value in config.items():
            if key.isupper():
                setattr(solver,key,value)
        for n in PANEL['grids']:
            name = config['family_id']+'_'+str(n)
            path = args.out/(name+'.csv')
            ev = solver.Evolution(n,1,PANEL['dt'])
            samples = []
            for step in range(round(PANEL['end']/PANEL['dt'])+1):
                if step%2==0:
                    row = ev.observe(step*PANEL['dt'])
                    row.update(periodic_snapshot(ev.field(ev.v),config['NU']))
                    samples.append(row)
                if step<round(PANEL['end']/PANEL['dt']):
                    ev.advance(PANEL['dt'])
            with path.open('w',newline='') as f:
                writer=csv.DictWriter(f,fieldnames=list(samples[0]));writer.writeheader()
                for row in samples:
                    writer.writerow({k:format(float(v),'.17g') for k,v in row.items()})
            manifest.append(dict(csv=path.name,id=name,split=config['split'],family_id=config['family_id'],
                                 initial_condition_sha256=digest(initial),viscosity=str(config['NU'])))
            summary.append(dict(id=name,samples=len(samples),
                local_global_sign_disagreements=int(sum((r['net']>0)!=(r['P_mean']-r['D_mean']>0) for r in samples)),
                initial_global_rate=samples[0]['P_mean']-samples[0]['D_mean'],
                final_global_rate=samples[-1]['P_mean']-samples[-1]['D_mean'],
                high_mode_fraction_max=max(r['high_enstrophy_fraction'] for r in samples)))
            print(name,'completed',flush=True)
    (args.out/'csv_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    subprocess.run([sys.executable,'-B','-m','integration.ns_trace',
                    '--manifest',str(args.out/'csv_manifest.json'),'--out',str(args.out/'proposal.json')],
                   check=True,timeout=20,env=__import__('os').environ.copy() |
                   {'PYTHONPATH':str(ROOT/'runtime/core')})
    response = subprocess.run([sys.executable,'-B',str(ROOT/'drnas.py'),'--file',str(args.out/'proposal.json'),
                              '--out',str(args.out/'jobs'),'--seconds','30'],
                             check=True,text=True,capture_output=True,timeout=45)
    (args.out/'response.json').write_text(response.stdout)
    result = json.loads(response.stdout)
    if result['verdict']!='RESEARCH_ONLY' or result['claims']:
        raise ValueError('sampled data incorrectly promoted')
    summary = {'panel_sha256':frozen['panel_sha256'],'runs':summary,'verdict':result['verdict'],
               'case_count':len(result['critical_bound']['cases']),
               'candidate_statuses':[c['status'] for c in result['critical_bound']['candidates']],
               'max_balance_defects':{k:v['max_relative_enstrophy_defect'] for k,v in result['critical_bound']['cases'].items()},
               'global_regularity':'OPEN','resolution_scope':'24^3 and 32^3 smoke panel; no continuum error bound',
               'outputs':{p.name:sha(p) for p in args.out.glob('*.csv')}}
    (args.out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps({k:v for k,v in summary.items() if k not in ('outputs','max_balance_defects')},indent=2))


if __name__=='__main__':
    main()
