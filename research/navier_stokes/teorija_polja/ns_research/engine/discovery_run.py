"""Plan new T³ tests from disagreement of two frozen, dimensionless models."""
from fractions import Fraction
import math
import numpy as np
from common import nhc, read, require, save
from fluid3d import discovery, nemesis
from fluid3d.core import Field
import physics_first as physics
from shell_balance import ADV_LIMIT, VISC_LIMIT


def candidates(source, first, frozen):
    """No integration here. Change the shape while preserving E(0), viscosity and dt."""
    if not {'single', 'combined'} <= frozen['models'].keys():
        return []
    n = max(16, source['n'])
    h = source['T']/source['steps']
    nu = float(Fraction(source['nu']))
    k, q, mask = physics.grid(n)
    field = Field(n)
    options = []
    for case, extra in [('tg', {}), ('mixed', {}), ('random', {'seed':17}), ('random', {'seed':18})]:
        spec = dict(case=case, n=n, nu=source['nu'], steps=10, T=10*h,
                    amplitude=math.sqrt(2*first['E']), **extra)
        a = physics.initial(spec, k, q, mask)
        v = physics.inv(a)
        adv = float(h*n*np.max(np.abs(v).sum(axis=0))/(2*np.pi))
        visc = float(h*nu*q[mask].max())
        joint = field.observe(a,k,nu,None)
        rhs = physics.initial_response(a,k,q,mask,nu)
        score = discovery.disagreement(frozen, discovery.features(joint), rhs,
                                       h*math.sqrt(2*joint['Z']))
        options.append(dict(spec=spec, cfl_adv=adv, cfl_visc=visc, **score,
                            eligible=adv <= ADV_LIMIT and visc <= VISC_LIMIT and score['score'] > 1e-8))
    return sorted(options, key=lambda x: -x['score'])


def assess(frozen, rows, reports, names, start=0):
    aligned = {axis:data[start:] for axis,data in rows.items()}
    margin = discovery.uncertainty([discovery.response(seq) for seq in aligned.values()])
    checks = {axis:discovery.evaluate(frozen, seq, margin) for axis,seq in aligned.items()}
    warnings = {axis:reports[k]['warning']+reports[k]['fluid3d']['warnings']
                for axis,k in names.items()}
    reference = discovery.response(rows['base'][start:])
    differences = {}
    for axis, data in rows.items():
        if axis == 'base':
            continue
        delta = discovery.response(data[start:]) - reference
        error = float(np.linalg.norm(delta)/max(discovery.EPS, np.linalg.norm(reference)))
        differences[axis] = error
        if error > physics.POLICY['refinement_relative_tolerance']:
            warnings[axis].append('ACCELERATION_MISMATCH')
    return dict(trajectories=dict(names), checks=checks, warnings=warnings,
                sign_targets=discovery.sign_targets(aligned), next_signs=discovery.next_signs(frozen,aligned),
                response_margin=margin.tolist(),
                response_relative_l2=differences, verdict=discovery.verdict(checks, warnings))


def lost_on_transfer(source, probe):
    return [k for k, status in source['verdict'].items()
            if k != 'physics' and status == 'REPLICATED_NUMERICAL_PATTERN'
            and probe['verdict'].get(k) in ('CONTRADICTED_ON_ALL_GRIDS', 'NO_CONSISTENT_GAIN')]


def run(folder, todo, reports, budget, execute, trial, replay):
    """Freeze once. Probe at most two shapes, spending the same wall-clock budget."""
    result = dict(schema=discovery.SCHEMA, target=discovery.TARGET, source='coarse',
                  baseline=discovery.BASELINE, learned_target=discovery.RESIDUAL,
                  deployed='physics', family_gate='UNKNOWN',
                  relative_l2_limit=discovery.LIMIT, budget=budget, used=0, probes=[],
                  scope='RESEARCH_ONLY', proof=False, causal=False, verified_claims=[])
    if not budget:
        return dict(result, stop='DISABLED')

    def load(name):
        return read(folder/name/'physics_first.json')

    def align(base, control, axis):
        rows = nemesis.align(load(base), load(control), todo[base], todo[control],
                             physics.initial_match, axis)
        require(rows is not None, 'incompatible discovery control')
        return rows

    source = load('coarse')
    base = source['rows']
    frozen = discovery.train(base)
    if not frozen:
        return dict(result, stop='INSUFFICIENT_TRAINING_SIGNAL')
    options = candidates(todo['coarse'], base[0], frozen)
    plan = dict(frozen=frozen, options=options)
    # On replay regenerate both the model and the experiment order before loading probes.
    path = folder/'discovery_plan.json'
    if replay:
        require(nhc.digest(plan) == nhc.digest(read(path)), 'discovery plan changed')
    else:
        save(path, plan)
    result.update(plan)
    holdout = dict(base=base, time=align('coarse','half_dt','time'),
                   space=align('half_dt','fine','space')[::2])
    names = dict(base='coarse', time='half_dt', space='fine')
    result['holdout'] = assess(frozen, holdout, reports, names, frozen['split'])
    if any(result['holdout']['warnings'].values()):
        return dict(result, stop='SOURCE_WARNING')

    for index, option in enumerate(options):
        if not option['eligible']:
            continue
        name = 'probe_' + str(len(result['probes']))
        spec = option['spec']
        execute(name, spec)
        result['used'] += 1
        data = load(name)
        require(not physics.initial_match(source['initial_modes'], data['initial_modes']),
                'identical discovery field')
        require(physics.err(base[0]['E'], data['rows'][0]['E']) <= 1e-10,
                'different initial discovery energy')
        names, rows = dict(base=name), dict(base=data['rows'])
        assessment = assess(frozen, rows, reports, names)
        probe = dict(option=index, **assessment)
        result['probes'].append(probe)
        check = assessment['checks']['base']
        if assessment['warnings']['base'] or check['status'] != 'EVALUATED':
            probe['decision'] = 'INCONCLUSIVE'
            if len(result['probes']) < 2 and budget-result['used'] >= 3:
                continue
            return dict(result, stop='INCONCLUSIVE')
        for family in ('physics','single','combined'):
            require(physics.err(option[family], check['models'][family]['first_prediction']) <= 1e-8,
                    'initial discovery prediction mismatch')
        # A clean disagreement deserves both controls, including when both models fail.
        for axis in ('time','space'):
            control = trial(spec, axis)
            if result['used'] >= budget or not control:
                probe['decision'] = 'MISSING_CONTROL'
                return dict(result, stop='BUDGET' if result['used'] >= budget else 'GRID_LIMIT')
            key = name+'_'+axis
            execute(key, control)
            result['used'] += 1
            rows[axis] = align(name, key, axis)
            names[axis] = key
            probe.update(assess(frozen, rows, reports, names))
        probe['decision'] = 'TESTED_BOTH_AXES'
        lost = lost_on_transfer(result['holdout'], probe)
        if budget-result['used'] >= 3 and not any(probe['warnings'].values()):
            key = name+'_viscosity'
            changed = dict(spec, nu=str(Fraction(spec['nu'])/2))
            controls = {axis:trial(changed,axis) for axis in ('time','space')}
            if not all(controls.values()):
                return dict(result,stop='GRID_LIMIT')
            execute(key, changed)
            result['used'] += 1
            other = load(key)
            require(physics.initial_match(data['initial_modes'], other['initial_modes']),
                    'viscosity control changed the initial velocity')
            other_rows,other_names = dict(base=other['rows']),dict(base=key)
            for axis,control in controls.items():
                child = key+'_'+axis
                execute(child,control)
                result['used'] += 1
                other_rows[axis] = align(key,child,axis)
                other_names[axis] = child
            sensitivity = assess(frozen,other_rows,reports,other_names)
            reason = 'LOST_ON_TRANSFER' if lost else 'VISCOSITY_SENSITIVITY'
            result['viscosity'] = dict(reason=reason, families=lost, parent=name,
                                       spec=changed, **sensitivity)
        return dict(result, stop='CONTROLS_COMPLETE')
    return dict(result, stop='NO_ELIGIBLE_FIELD')
