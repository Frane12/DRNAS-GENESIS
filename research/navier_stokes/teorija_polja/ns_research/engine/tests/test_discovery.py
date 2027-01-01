"""Chronological selection, adversarial controls and the numerical evidence boundary."""
import copy
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
from common import read, save
from fluid3d import discovery as d
import discovery_run
import plan


def series(steps=20):
    rows = []
    for i, t in enumerate(np.linspace(0, 1, steps+1)):
        joint = dict(Z=.5, E=.5, P=t, Q=t*t, principal=dict(P=[0.,t*t,0.],
                     Q=[t**3,0.,0.], middle_Y=t**4), overlap=t**5, total_work=t,
                     work=[0.,0.,0.,0.], helicity=0.)
        rows.append(dict(t=float(t), P=t*t, D=0., Z=.5, E=.5, Htau=0., H=0., joint=joint))
    return rows


class Discovery(unittest.TestCase):
    def test_selects_product_and_sum_on_prefix_only(self):
        x = dict(a=np.sin(np.arange(24)), b=np.cos(2*np.arange(24)))
        for y, terms in [(x['a']*x['b'], [['a','b']]), (x['a']-2*x['b'], [['a'],['b']])]:
            result = d.synthesize(x, y)
            self.assertEqual(result['models']['combined']['terms'], terms)
            self.assertLess(result['models']['combined']['validation_l2'], 1e-10)
            self.assertEqual(result['searched'], 4)
        rows = series()
        original = d.train(rows)
        rows[13:] = [None]*8
        self.assertEqual(d.train(rows), original)
        self.assertEqual(original['validation_cuts'], [6,9,12])
        self.assertIsNone(d.train(series(19)))
        self.assertIsNone(d.synthesize(x, np.ones(24)))
        self.assertIsNone(d.fit(np.stack([x['a'], x['a']], axis=1), x['b']))

    def test_witness_and_missing_or_inconsistent_controls(self):
        rows = series()
        model = d.train(rows)
        bad = copy.deepcopy(rows)
        for r in bad:
            r['P'] *= -1
        check = d.evaluate(model, bad[12:])
        witness = check['models']['single']['first_opposite_sign']
        self.assertEqual(witness['start'], bad[12]['t'])
        self.assertEqual(witness['end'], bad[13]['t'])
        data = dict(base=rows,time=rows,space=rows)
        names = {axis:axis for axis in data}
        reports = {axis:dict(warning=[],fluid3d=dict(warnings=[])) for axis in names}
        def assess():
            return discovery_run.assess(model,data,reports,names,12)
        self.assertEqual(assess()['verdict']['single'], 'REPLICATED_NUMERICAL_PATTERN')
        reports['time']['warning'] = ['TAIL_WARNING']
        self.assertEqual(assess()['verdict']['single'], 'REFINE')
        reports['time']['warning'] = []
        data['space'] = bad
        self.assertIn('ACCELERATION_MISMATCH', assess()['warnings']['space'])
        self.assertEqual(assess()['verdict']['single'], 'UNRESOLVED')
        self.assertEqual(d.verdict({'base':check},{'base':[]})['single'], 'UNRESOLVED')
        self.assertEqual(d.evaluate(model, rows[:4])['status'], 'INSUFFICIENT')
        with self.assertRaises(ValueError):
            d.evaluate(model, rows[::-1])

    def test_budget_and_stopping(self):
        config = read('configs/quick.json')
        for n in (-1, 8, True, 1.5):
            with self.assertRaises(ValueError):
                plan.valid(dict(config,probe_budget=n))
        self.assertEqual(discovery_run.run(None,{}, {},0,None,None,False)['stop'], 'DISABLED')
        self.assertEqual(discovery_run.lost_on_transfer(
            dict(verdict={'single':'REPLICATED_NUMERICAL_PATTERN'}),
            dict(verdict={'single':'UNRESOLVED'})), [])

    def test_replay_order_retry_and_viscosity(self):
        # Synthetic rows exercise the planner. Actual fields have separate CLI coverage.
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            jobs, reports = {}, {}
            spec = dict(case='jet', n=16, nu='1/10', steps=20, T=1.)
            def execute(name, job):
                jobs[name] = job
                rows = series(job['steps'])
                mode = 1 if job['case']=='jet' else 2
                if mode==2:
                    for r in rows:
                        r['P'] *= -1
                reports[name] = dict(warning=[], fluid3d=dict(warnings=[]))
                (root/name).mkdir(exist_ok=True)
                save(root/name/'physics_first.json',dict(rows=rows,initial_modes=[[mode,0,0,1,0,0,0,0,0]]))
            execute('coarse',spec)
            execute('half_dt',dict(spec,steps=40))
            execute('fine',dict(spec,steps=40,n=24))
            model = d.train(series())
            point = d.features(series()[0]['joint'])
            options = [dict(eligible=True,spec=dict(spec,case=case),**d.disagreement(model,point,0.,.05))
                       for case in ('tg','mixed')]
            def run(budget, replay=False, warn=False):
                def step(name, job):
                    execute(name, job)
                    if warn and name=='probe_0':
                        reports[name]['warning'] = ['STEP_WARNING']
                with patch.object(discovery_run,'candidates',return_value=options):
                    return discovery_run.run(root,jobs,reports,budget,step,plan.trial,replay)
            short = run(1)
            self.assertEqual((short['stop'],short['used']),('BUDGET',1))
            self.assertEqual(short['probes'][0]['verdict']['combined'],'UNRESOLVED')
            result = run(7)
            self.assertEqual(result,run(7,replay=True))
            self.assertEqual(result['used'],6)
            self.assertEqual(result['viscosity']['spec']['nu'],'1/20')
            self.assertEqual(set(result['viscosity']['checks']),{'base','time','space'})
            retry = run(4,warn=True)
            self.assertEqual([p['option'] for p in retry['probes']], [0,1])
            self.assertNotIn('viscosity',retry)
            self.assertEqual(retry['used'],4)
            reports['coarse']['warning'] = ['TAIL_WARNING']
            self.assertEqual(run(4)['stop'],'SOURCE_WARNING')
            options.reverse()
            with self.assertRaisesRegex(ValueError,'discovery plan changed'):
                run(4,replay=True)
