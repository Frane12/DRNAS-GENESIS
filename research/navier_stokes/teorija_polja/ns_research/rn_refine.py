"""Spatial refinement only. Same TG case, unit amplitude, nu, T, dt and masks."""
import csv
import json
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent/'engine'))
import capture_run
import active_g_audit
from common import require, save, read


def summary(path):
    rr = capture_run.analyse(path)
    rn = rr['rn_core']
    require(active_g_audit.one(path)[0]['rn_core'] == rn == read(path/'rn_core.json'), 'replay')
    sc = read(path/'scale_audit.json')
    with (path/'history.csv').open() as f:
        rows = [{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]
    samples=[json.loads(line) for line in (path/'scale_stream.jsonl').read_text().splitlines()]
    require(len(rows)==len(samples)==281 and abs(rows[0]['Z']-1.5)<1e-12, 'TG mismatch')
    print('RN_SUMMARY',json.dumps(dict(spec=read(path/'spec.json'),dual=read(path/'second_solver.json'),
          warning_t=sc['first_warning_t'],peak=rr['Z_max_factor'],flags=rn['flags'],count=len(rn['records']))))
    for record in rn['records']:
        print('RN_RECORD',json.dumps({k:v for k,v in record.items() if k!='regions'}))
        for cut,regions in record['regions'].items():
            print('RN_CUT',cut,json.dumps(regions['core']))
    # Include compact per-step data for matched-time comparisons.
    keys = ['t','E','Z','P','D','rn_defect','rn_rhs']
    for cut in (50,70,90):
        keys.extend('rn%d_'%cut+k for k in ('positive','negative','signed','omega_form',
            'material','material_abs','balance_abs','flux_out','motion','grid_residual',
            'storage','storage_rate','z_share','volume'))
    print('RN_KEYS',json.dumps(keys+['tail_Z','cfl_adv','cfl_visc']))
    for r,s in zip(rows,samples):
        print('RN_DATA',json.dumps([r[k] for k in keys]+[s[k] for k in ('tail_Z','cfl_adv','cfl_visc')],allow_nan=False))
    return rr


if __name__=='__main__':
    grid=int(sys.argv[1])
    require(grid in (48,64,96),'grid')
    out=Path(sys.argv[2])
    spec=dict(case='tg',n=grid,T=7,nu='0.015',steps=280)
    data=capture_run.compute(out/'dns',spec)
    check=summary(out/'dns')
    require(data == check,'replay mismatch')
    save(out/'validated.json',check)
    print('RN_VALIDATED',grid)
