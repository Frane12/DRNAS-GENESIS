"""Cross-checks for acceleration, the transfer gate and free material predictions."""
import copy
from pathlib import Path
import tempfile
import unittest
import numpy as np
from common import read, save
from fluid3d import discovery as core, nhc
import audit_discovery as audit
import discovery_panel as panel
import repair_forecast as repair
from test_discovery import series


class PhysicsFirst(unittest.TestCase):
    def test_exact_and_omission(self):
        signs = audit.rational()['rows']
        self.assertEqual([r['growth'] for r in signs],['1/20','0','-1/20','-1/2'])
        self.assertEqual([r['acceleration'] for r in signs],
                         ['7823/10000','303/400','7383/10000','503/400'])
        controls = audit.ablation()
        self.assertEqual(len(controls),8)
        self.assertGreater(abs(controls[-1]['projection']),1.)
        self.assertGreater(controls[-1]['omission_error'],.1)
        self.assertGreater(abs(controls[-1]['transport'][0][1]),1e-4)

    def test_left_only_and_fallback(self):
        rows = series()
        for r in rows:
            r['R0'] = 1+r['t']
        model = core.train(rows)
        x,rhs,delta = core.inputs(rows)
        rate = (core.response(rows)-rhs)/delta
        prefix = model['split']
        self.assertEqual(model,core.synthesize({k:v[:prefix] for k,v in x.items()},
                                              rate[:prefix],delta[:prefix]))
        other = copy.deepcopy(rows)
        for r in other:
            r['D'] += r['t']*100
        other[-1] = dict(t=rows[-1]['t'])
        a,b = (core.forecast(model,r) for r in (rows,other))
        for key in a:
            np.testing.assert_array_equal(a[key],b[key])
        self.assertEqual(x['slope'][0],0.)
        rows = series()
        for i,r in enumerate(rows[:-1]):
            r['R0'] = core.response(rows)[i]
        frozen = core.train(rows)
        self.assertEqual(frozen['candidate'],'physics')
        estimates = core.forecast(frozen,rows)
        np.testing.assert_array_equal(estimates['forecast'],estimates['physics'])

    def test_real_grid_spread(self):
        data = {k:series() for k in ('base','time','space')}
        for r in data.values():
            r[0].update(P=-.2,R0=.01)
        data['space'][0]['R0'] = -.03
        targets = core.sign_targets(data)
        self.assertEqual(targets['growth']['signs'][0],-1)
        self.assertEqual(targets['acceleration']['signs'][0],0)
        self.assertGreaterEqual(targets['acceleration']['margin'][0],.04)
        flags = {k:[] for k in data}
        checks = {k:dict(status='EVALUATED',gain_over_physics=.1,
                         models=dict(forecast=dict(status='WITHIN_TOLERANCE'))) for k in data}
        self.assertEqual(panel.decision(checks,flags)['status'],'PASS')
        checks['time']['gain_over_physics'] = .01
        self.assertEqual(panel.decision(checks,flags)['status'],'UNKNOWN')
        for c in checks.values():
            c['gain_over_physics'] = -.05
        self.assertEqual(panel.decision(checks,flags)['status'],'REFUTED')
        flags['space'] = ['SPECTRAL_TAIL']
        self.assertEqual(panel.decision(checks,flags)['status'],'REFINE')

    def test_unseen_families(self):
        config = read(panel.CONFIG)
        groups = {s['family'] for s in config['tests'].values()}
        self.assertEqual(groups,{'oblique','beltrami','mixed','tg','multiband'})
        self.assertNotIn(config['train']['family'],groups)
        with self.assertRaises(ValueError):
            panel.register({}, {}, {})
        cases = {k:dict(spec=s,gate=dict(status='PASS'),checks={},initial_energy=.875)
                 for k,s in config['tests'].items()}
        long = dict.fromkeys(config['rollouts'])
        def promote():
            return panel.register(cases,long,dict(candidate='single'))
        self.assertEqual(promote()['deployed'],'single')
        cases['weak_visc']['gate'] = dict(status='REFINE')
        self.assertEqual(promote()['deployed'],'physics')
        cases['tg']['gate'] = dict(status='REFUTED',gains=[-.2]*3)
        self.assertEqual(promote()['nemesis'],'tg')
        self.assertEqual(promote()['R3']['status'],'UNKNOWN')
        cases['tg']['spec'] = config['train']
        with self.assertRaises(ValueError):
            promote()

    def test_nhc_and_independent_raw(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            spec = read(panel.CONFIG)['tests']['strong']
            rows = panel.simulate(p,spec,'time',1)
            self.assertEqual(audit.raw(p,spec,'time',1)['nodes'],3)
            rows[1]['joint']['acceleration']['transport'][1][0] += .5
            with self.assertRaises(ValueError):
                nhc.verify_frame(rows[1]['joint'],rows[1])
            f = read(p/'time.json')
            f['rows'][1]['R0'] *= 1.01
            save(p/'time.json',f)
            with self.assertRaises(ValueError):
                audit.raw(p,spec,'time',1)

    def test_no_doubling_and_tail(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)/'reference.json'
            spec = read(panel.CONFIG)['tests']['weak']
            repair.simulate(spec,(10,12,10),.02,.04,p)
            paths = {k:p for k in ('forecast','base','time','space')}
            self.assertEqual(repair.summarize(paths)['records'][0]['status'],'UNKNOWN')
            data = read(p)
            data['rows'][1]['tail'] = .1
            save(p,data)
            self.assertEqual(repair.summarize(paths)['records'][0]['status'],'REFINE')
