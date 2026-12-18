"""CAPTURE07: post-process first-hit ledgers, with optional fresh Galerkin run."""
import argparse, csv, importlib.util, json, math
from pathlib import Path
import numpy as np

def load_base():
    path=Path(__file__).resolve().parents[1]/'capture06'/'capture.py'
    spec=importlib.util.spec_from_file_location('capture06',path)
    mod=importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod

def cascade(block, E0, nu):
    records=block['records']; scale=math.sqrt(2*E0)
    pairs=[]; prefix=[]; sumA=0.; inv=0.; total_tau=0.; max_identity=0.; max_clock=0.
    for i,e in enumerate(records):
        A=e['cost']; signed=e['signed_damping']; U=e['U']
        deltaJ=e['J_end']-e['J_start']
        correction=A-signed
        # Exact continuum accounting: A = signed U - delta J + return correction.
        e.update(delta_J=deltaJ,return_correction=correction,
                 cost_balance_error=abs(A-U+deltaJ-correction),
                 clock_balance_error=abs(e['energy_loss']-2*nu*e['delta_tau']),
                 cost_normalized=scale*A,clock_normalized=e['delta_tau']/scale)
        max_identity=max(max_identity,e['cost_balance_error']); max_clock=max(max_clock,e['clock_balance_error'])
        sumA+=A; inv+=1/A; total_tau+=e['delta_tau']
        prefix.append(dict(m=i+1,cost_sum=sumA,K_sample=scale*sumA/(i+1)**2,
                           inverse_cost_sum=inv,clock_spent=total_tau,
                           clock_lower_bound=math.log(block['factor'])**2*inv))
        if i:
            p=records[i-1]
            dU=U-p['U']; dJ=deltaJ-p['delta_J']; dR=correction-p['return_correction']
            pairs.append(dict(j=i,ratio=A/p['cost'],clock_ratio=e['delta_tau']/p['delta_tau'],
                              delta_cost=A-p['cost'],delta_U=dU,delta_delta_J=dJ,delta_return=dR,
                              balance_error=abs(A-p['cost']-(dU-dJ+dR)),
                              U_positive_ratio=e['U_positive']/p['U_positive'] if p['U_positive']>0 else None,
                              stretch_change=e['U_stretch']-p['U_stretch'],
                              transport_change=e['U_transport']-p['U_transport'],
                              deformation_change=e['U_deform']-p['U_deform'],
                              pressure_change=e['U_pressure']-p['U_pressure'],
                              viscous_change=e['U_visc']-p['U_visc']))
    blocks=[]; m=1
    while 2*m<=len(records):
        group=records[m:2*m]; A=sum(e['cost'] for e in group)
        blocks.append(dict(start=m+1,end=2*m,reciprocal=sum(1/e['cost'] for e in group),
                           cauchy_lower=m*m/A,clock=sum(e['delta_tau'] for e in group)))
        m*=2
    return dict(factor=block['factor'],count=len(records),records=records,pairs=pairs,prefix=prefix,
                dyadic_blocks=blocks,strict_increases=sum(p['ratio']>1+1e-6 for p in pairs),
                last_ratio=pairs[-1]['ratio'] if pairs else None,
                max_record_balance_error=max_identity,max_clock_balance_error=max_clock,
                status='SAMPLED_NOT_CERTIFIED')

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,default=32); p.add_argument('--nu',type=float,default=.005)
    p.add_argument('--case',choices=['tg','random','mixed','recovery','shear','beltrami'],default='tg')
    p.add_argument('--seed',type=int,default=17); p.add_argument('--dt',type=float,default=.005)
    p.add_argument('--T',type=float,default=5.); p.add_argument('--amplitude',type=float,default=1.)
    p.add_argument('--out',type=Path,default=Path('capture-out'))
    p.add_argument('--replay',action='store_true',help='Use existing CAPTURE06 history.csv and summary.json')
    a=p.parse_args(); base=load_base()
    if not a.replay: base.run(a.n,a.nu,a.case,a.dt,a.T,a.out,a.seed,a.amplitude)
    summary=json.loads((a.out/'summary.json').read_text())
    with (a.out/'history.csv').open() as f:
        rows=[{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]
    series={}
    for name,factor in [('doubling',2.),('sqrt2',math.sqrt(2.)),('quarter_octave',2.**.25)]:
        block=base.record_cost(rows,factor)
        series[name]=cascade(block,summary['E0'],summary['nu'])
    result=dict(capture_version=7,case=summary['case'],n=summary['n'],nu=summary['nu'],
                seed=summary['seed'],amplitude=summary.get('amplitude',1.),E0=summary['E0'],
                Z0=summary['Z0'],Zmax=summary['Z_max'],projected_Pdot_relative=summary['projected_Pdot_relative'],
                tau_budget=summary['E0']/(2*summary['nu']),series=series,
                status='RESEARCH_ONLY',note='Factors are separate overlapping analyses, not independent samples. Finite prefix K is not an a priori bound.')
    (a.out/'cascade.json').write_text(json.dumps(result,indent=2,allow_nan=False))
    print(json.dumps({**{k:v for k,v in result.items() if k!='series'},'series':{
        k:{'count':v['count'],'strict_increases':v['strict_increases'],
           'costs':[e['cost'] for e in v['records']],'clocks':[e['delta_tau'] for e in v['records']],
           'U_signed':[e['U'] for e in v['records']],
           'ratios':[e['ratio'] for e in v['pairs']],
           'prefix_K':[e['K_sample'] for e in v['prefix']],
           'max_record_balance_error':v['max_record_balance_error'],
           'max_clock_balance_error':v['max_clock_balance_error']} for k,v in series.items()}}),flush=True)

if __name__=='__main__': main()
