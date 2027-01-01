"""One evolving Galerkin field with both online observers and a second FFT code."""
from contextlib import redirect_stdout
from fractions import Fraction as Q
import csv
import json
import math
import sys
import numpy as np
from common import require, save, read, Path
from exact import coefficients, evaluate
import autoflag
import scale_budget
import ns3d
import physics_first
from fluid3d import genesis, POLICY as JOINT_POLICY
from shell_balance import balance, ADV_LIMIT, VISC_LIMIT, TAIL_LIMIT, BALANCE_LIMIT

def compute(path, spec):
    path.mkdir(parents=True,exist_ok=False)
    save(path/'spec.json', spec)
    n = spec['n']
    nu = float(Q(spec['nu']))
    h = spec['T']/spec['steps']
    case = spec['case']
    d = Q(spec.get('d','1'))
    a = spec.get('amplitude',1.)
    require(n%2 == 0 and n>=12 and nu>0 and h>0 and a>0, 'bad grid/physics')
    require(case in ('tg','mixed','random','jet','beltrami','shear','recovery'), 'case')
    require(case!='jet' or a==1, 'jet amplitude')
    dual = ns3d.FourierFlow(ns3d.Case(n,h,nu,spec['T']))
    flags = autoflag.Capture(path,window=12,post=4,max_snapshots=spec.get('snapshots',0))
    scales = scale_budget.ScaleCapture(path)
    errors = []
    physics = physics_first.Audit(spec)
    initial = []
    b = None
    def observe(row,ah,u,w,sw,lap,k,mask,q,dt,visc):
        nonlocal b
        if b is None:
            b = dual.project(dual.forward(u))
            initial.append(row)
        else:
            b,_ = dual.step(b,h)
        # Compare trajectories, not just conservation of two scalar averages.
        errors.append(float(np.max(abs(dual.inverse(b)-u))))
        require(errors[-1]<1e-6 * max(1.,np.max(abs(u))), 'inconsistent independent FFT')
        physics.add(ah,k,q,mask,visc,row,(u,w,sw,lap))
        flags.observe(row,ah,u,w,sw,lap,k,mask,q,dt,visc)
        scales.observe(row,ah,u,w,sw,lap,k,mask,q,dt,visc)
    error = None
    with (path/'native.log').open('w') as f, redirect_stdout(f):
        try:
            autoflag.load_base().run(n,nu,case,h,spec['T'],path,seed=spec.get('seed',17),
                        amplitude=a,observer=observe,witness_d=float(d))
        except BaseException as ex:
            error=ex
            raise
        finally:
            flags.close(error)
            scales.finish(error)
    require(len(errors)==spec['steps']+1,'truncated trajectory')
    out = {'max_field_error':max(errors),'steps_verified':len(errors)-1}
    if case=='jet':
        c=coefficients(d)
        exact=evaluate(c,Q(spec['nu']))
        r=initial[0]
        check={'E':(c['E'],r['E']),'Z':(exact['Z'],r['Z']),'P':(c['P'],r['P']),
               'Y':(exact['Y'],r['P']-r['D']),'Ydot':(exact['Ydot'],r['Pdot']-r['Ddot']),
               'Htau':(exact['Htau'],r['Htau'])}
        out['jet_errors']={k:abs(float(a)-b) for k,(a,b) in check.items()}
        require(max(out['jet_errors'].values())<1.e-9, 't=0 jet mismatch')
    save(path/'second_solver.json',out)
    receipt=physics.receipt()
    receipt.update(spec_sha256=physics_first.sha(path/'spec.json'),history_sha256=physics_first.sha(path/'history.csv'),second_solver_sha256=physics_first.sha(path/'second_solver.json'))
    save(path/'physics_first.json',receipt)
    return analyse(path)

def analyse(path,replay=False):
    spec=read(path/'spec.json')
    s=read(path/'summary.json')
    info=read(path/'second_solver.json')
    scales=read(path/'scale_audit.json')
    with (path/'history.csv').open() as f:
        rows=[{k:float(x) for k,x in row.items()} for row in csv.DictReader(f)]
    receipt=read(path/'physics_first.json') if (path/'physics_first.json').is_file() else None
    require(receipt is not None and receipt.get('joint_policy') == JOINT_POLICY,
            'missing simultaneous 3D research receipt')
    genesis_error=None
    ledger=None
    if receipt is not None:
        scales_rows=[json.loads(line) for line in (path/'scale_stream.jsonl').read_text().splitlines()]
        require(len(receipt['rows'])==len(scales_rows)==len(rows),'physics scale provenance length')
        dt=spec['T']/spec['steps']
        # GENESIS identity on the stream actually consumed by CORE, against
        # the independently reconstructed NEMESIS field derivatives.
        genesis_error=0.
        for x,y in zip(receipt['rows'],scales_rows):
            for actual,expected in ((y['H'],x['H']),(y['Z'],x['Z']),
                                    (y['G']-4*y['H']**2,x['Htau'])):
                delta=physics_first.err(actual,expected)
                require(delta<=physics_first.POLICY['max_relative_error'],'GENESIS scale mismatch')
                genesis_error=max(genesis_error,delta)
            require(abs(x['t']-y['t'])<1e-10 and physics_first.matching_bands(x['bands'],y['bands']),
                    'same-field scale ledger mismatch')
            expected={k:x[k] for k in ('E','P','D','tail_Z')}
            expected.update(cfl_adv=dt*x['adv_rate'], cfl_visc=dt*x['visc_rate'])
            require(all(physics_first.err(y[k],v)<=physics_first.POLICY['max_relative_error']
                        for k,v in expected.items()),'scale control mismatch')
            warning=y['tail_Z']>TAIL_LIMIT or y['cfl_adv']>ADV_LIMIT or y['cfl_visc']>VISC_LIMIT
            require(y['warning'] is warning,'scale warning mismatch')
        require(scales['warning_samples']==sum(r['warning'] for r in scales_rows)
                and scales['max_tail']==max(r['tail_Z'] for r in scales_rows),'scale summary mismatch')
        ledger=balance(scales_rows,float(Q(spec['nu'])))

        if replay: physics_first.replay(path,spec,rows,receipt)
    events=[json.loads(l) for l in (path/'events.jsonl').read_text().splitlines()]
    warn={k for e in events for k in e.get('flags',[]) if k.endswith('WARNING')}
    require(len(rows)==spec['steps']+1==scales['samples'] and
            abs(rows[-1]['t']-spec['T'])<1e-10 and
            events[-1]['kind']=='END' and not events[-1]['error'] and not scales['error'],
            'incomplete CAPTURE')
    require(all(math.isfinite(x) for r in rows for x in r.values()),'nonfinite')
    for key in ('E_error','Z_error','div','projected_Pdot_relative','H_identity_error'):
        require(s[key]<1e-8,'balance '+key)
    # Integrate signed acceleration and the independent nonnegative square term.
    h0=rows[0]['H']
    charge=h0
    square=0.
    err=0.
    records=[]
    mult=2
    for p,r in zip(rows,rows[1:]):
        dtau=r['tau']-p['tau']
        require(dtau>=-1e-12, 'clock reversal')
        def increment(f,k):
            return dtau*f*(p[k]+(r[k]-p[k])*f/2)
        while p['Z'] < mult*s['Z0'] <= r['Z']:
            f=math.log(mult*s['Z0']/p['Z'])/math.log(r['Z']/p['Z'])
            budget=charge+increment(f,'G')
            records.append(dict(n=len(records)+1,t=p['t']+f*(r['t']-p['t']),
                         tau=p['tau']+f*dtau,B=budget,weight=(len(records)+1)/budget if budget>0 else None))
            mult*=2
        charge+=increment(1,'G')
        square+=increment(1,'H_damping')
        err=max(err,abs(charge-square-r['H']))
    if ledger and ledger['worst']['error']>BALANCE_LIMIT:
        warn.add('SHELL_BALANCE_WARNING')
    if err>BALANCE_LIMIT or s['F_H_ledger_error']>BALANCE_LIMIT:
        warn.add('QUADRATURE_WARNING')
    if scales['warning_samples']:
        warn.add('SCALE_WARNING')
    rho=max(r['Z']/s['Z0'] for r in rows)
    record_screen=dict(scope='SAMPLED_ONLY', count=len(records),
        max_normalized_B=max((r['B']/(r['n']**2*math.log1p(r['n'])) for r in records),default=None),
        sum_n_over_B=sum(r['weight'] for r in records) if all(r['weight'] is not None for r in records) else None,
        universal_bound='UNKNOWN')
    return dict(case=spec['case'],n=spec['n'],steps=spec['steps'],T=spec['T'],nu=spec['nu'],
        fluid3d=genesis.summary(receipt),
        shell_balance=ledger,F_H_ledger_error=s['F_H_ledger_error'],
        genesis_scale_error=genesis_error,E0=s['E0'],Z0=s['Z0'],Z_end=s['Z_end'],Z_max_factor=rho,
        omega_max=scales['omega_max'],integral_omega_sample=s['BKM_sample_integral'],
        first_t_positive_acceleration=next((r['t'] for r in rows if r['H']>1e-10 and r['Htau']>1e-10),None),
        last_H=rows[-1]['H'],signed_B_end=charge,clock_used=rows[-1]['tau'],
        clock_limit=s['tau_budget'],B_identity_error=err,records=records,
        record_screen=record_screen,max_tail=scales['max_tail'],max_energy_error=s['E_error'],max_Z_error=s['Z_error'],
        independent_fft_error=info['max_field_error'],events=events[-1]['events'],
        warning=sorted(warn),status='REFINE' if warn else 'SAMPLED_ONLY',
        physics_first=dict(status='SAME_FIELD_CHECKED' if receipt else 'LEGACY_UNCLASSIFIED',
            receipt_sha256=physics_first.sha(path/'physics_first.json') if receipt else None,
            regularity='UNKNOWN'))

if __name__=='__main__':
    print(compute(Path(sys.argv[1]),read(sys.argv[2])))
