"""Physical normalization, data separation, tamper and public-route checks."""
import copy
from fractions import Fraction as Q
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np
from integration.critical_bound import run, discover, encode
from integration.enstrophy_audit import audit
from integration.ns_trace import analyze, number, import_csv
from integration.ns_observables import periodic_snapshot
from integration.test_critical_bound import fixture


def sample(t,z,p,d,g):
    return {'t':t,'Z':z,'P':p,'D':d,'features':{'Gamma':g}}


def sampled_task():
    return {'domain':'PERIODIC_2PI','normalization':'VOLUME_MEAN','cases':[
        {'id':'train','split':'train','family_id':'field_a','initial_condition_sha256':'a'*64,
         'source_sha256':'b'*64,'viscosity':1,
         'samples':[sample(0,1,1,2,1),sample(1,1,3,2,3),sample(2,1,1,2,1),sample(3,1,3,2,3)]},
        {'id':'holdout','split':'holdout','family_id':'field_b','initial_condition_sha256':'c'*64,
         'source_sha256':'d'*64,'viscosity':1,
         'samples':[sample(0,2,1,2,'1.5'),sample(1,2,3,2,'2.5')]}]}


class SignedLedgerTest(unittest.TestCase):
    def test_signed_cancellation_preserves_prefix(self):
        f = fixture()
        for case in f['cases']:
            case['windows'][0].update(P=[4,4],D=[2,2],Z=[1,1])
            case['windows'][1].update(P=[-1,-1],D=[2,2],Z=[1,1])
        r = run(f)['cases']['train']
        self.assertEqual(r['A_upper'],2)
        self.assertEqual(r['signed_log_ratio'],[-1,-1])
        self.assertEqual(r['prefix_log_upper_max'],2)

    def test_negative_divisor_choice_and_audit(self):
        f = fixture()
        r = run(f)
        self.assertEqual(r['cases']['train']['windows'][0]['signed_log_increment'],[-3,Q(-1,2)])
        self.assertEqual(r['cases']['train']['signed_log_ratio'],[Q(-5,2),Q(5,2)])
        self.assertTrue(r['arithmetic_audit']['accepted'])
        serialized = json.loads(json.dumps(r['cases'],default=encode))
        self.assertTrue(audit(f,serialized)['accepted'])
        for key in ('A_upper','prefix_log_upper_max','signed_log_ratio'):
            bad = copy.deepcopy(serialized)
            bad['train'][key] = '0' if key!='signed_log_ratio' else ['0','0']
            self.assertFalse(audit(f,bad)['accepted'])
        bad = copy.deepcopy(serialized)
        bad['train']['windows'][0]['signed_log_increment'][1] = '-1'
        self.assertFalse(audit(f,bad)['accepted'])

    def test_missing_holdout_feature_cannot_erase_hypothesis(self):
        f = fixture()
        before = run(f)['candidates']
        del f['cases'][1]['windows'][0]['features']['Gamma']
        after = run(f)['candidates']
        self.assertEqual([x['powers'] for x in before],[x['powers'] for x in after])
        self.assertEqual(after[0]['status'],'INSUFFICIENT_HOLDOUT')
        self.assertEqual(after[0]['holdout']['UNRESOLVED'],1)


class TraceTest(unittest.TestCase):
    def test_sampled_status_events_and_train_only_followup(self):
        result = run({'sampled_traces':sampled_task()})
        self.assertEqual(result['interval_source'],'NONE_SAMPLES_ONLY')
        self.assertEqual(result['status'],'UNKNOWN')
        self.assertEqual(result['memory']['write'],'NOT_STORED')
        self.assertNotIn('arithmetic_audit',result)
        self.assertEqual(len(result['cases']['train']['events']),3)
        self.assertIsNone(result['cases']['train']['high_mode_fraction_max'])
        self.assertEqual(result['cases']['train']['events'][0]['event'],'SAMPLED_RETURN_TO_GROWTH')
        self.assertTrue(all(x['case']=='train' for x in result['next_experiments']))
        self.assertEqual(result['candidates'][0]['status'],'FINITE_SAMPLED_HOLDOUT_SUPPORTED')

    def test_group_source_and_duplicate_rejections(self):
        for key in ('family_id','initial_condition_sha256','source_sha256'):
            f = sampled_task()
            f['cases'][1][key] = f['cases'][0][key]
            with self.subTest(key=key),self.assertRaisesRegex(ValueError,'leakage'):
                analyze(f)
        f = sampled_task()
        f['cases'][1]['samples'] = copy.deepcopy(f['cases'][0]['samples'])
        for s in f['cases'][1]['samples']:
            for k in ('t','Z','P','D'):
                s[k] = str(s[k])+'.0'
        with self.assertRaisesRegex(ValueError,'duplicate measurements'):
            analyze(f)

    def test_exact_printed_measurements_and_bad_inputs(self):
        self.assertEqual(number('1.25e-2'),Q(1,80))
        for bad in (True,0.3,'nan','inf','1e9999','1/0','1e-100',' 1'):
            with self.subTest(bad=bad),self.assertRaises(ValueError):
                number(bad)
        for field,value in (('domain','R3'),('normalization','INTEGRAL')):
            f = sampled_task(); f[field] = value
            with self.assertRaises(ValueError):
                analyze(f)
        f = sampled_task(); f['cases'][0]['samples'][1]['t'] = 0
        with self.assertRaises(ValueError):
            analyze(f)

    def test_holdout_values_do_not_retrain(self):
        f = sampled_task()
        a = analyze(f)
        f['cases'][1]['samples'][1]['features']['Gamma'] = '0.5'
        b = analyze(f)
        self.assertEqual(a['candidates'][0]['test_threshold'],b['candidates'][0]['test_threshold'])
        self.assertEqual(b['candidates'][0]['status'],'REFUTED_ON_SAMPLES')
        self.assertEqual(a['next_experiments'],b['next_experiments'])

    def test_one_regime_requests_missing_data_without_threshold(self):
        f = sampled_task()
        for case in f['cases']:
            for s in case['samples']:
                s['P'] = 0
        r = analyze(f)
        self.assertEqual(r['candidates'],[])
        self.assertEqual(r['discovery_diagnostics']['missing_training_regimes'],['GROWTH'])
        self.assertEqual(r['discovery_diagnostics']['next_training_requirement'],
                         'NEW_INDEPENDENT_INITIAL_CONDITION_WITH_GROWTH')

    def test_csv_refuses_local_peak_substitution(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)/'trace.csv'
            p.write_text('t,omega2_mean,stretch,viscous\n0,2,4,-1\n1,3,2,-2\n')
            with self.assertRaisesRegex(ValueError,'not substitutes'):
                import_csv(p,{})
            p.write_text('t,Z_mean,P_mean,D_mean,E_mean\n0,1,2,3,1\n1,2,3,4,0.5\n')
            c = import_csv(p,{'id':'one'})
            self.assertEqual(c['samples'][0]['Z'],'1')
            self.assertEqual(len(c['source_sha256']),64)


class ObservableTest(unittest.TestCase):
    def grid(self,n=12):
        x = np.arange(n)*2*np.pi/n
        return np.array(np.meshgrid(x,x,x,indexing='ij'))

    def test_exact_heat_shear_normalization(self):
        x,y,z = self.grid()
        nu,amp = .25,2.
        u = np.array([amp*np.sin(y),np.zeros_like(x),np.zeros_like(x)])
        r = periodic_snapshot(u,nu)
        self.assertAlmostEqual(r['E_mean'],1.)
        self.assertAlmostEqual(r['Z_mean'],1.)
        self.assertAlmostEqual(r['D_mean'],.5)
        self.assertAlmostEqual(r['P_mean'],0.)
        self.assertAlmostEqual(r['peak_grid'],2.)

    def test_three_dimensional_budget_against_exact_fourier(self):
        from integration import ns_fourier as ns
        modes = [{'k':[1,0,0],'wave':'sin','amplitude':[0,2,0]},
                 {'k':[0,1,1],'wave':'cos','amplitude':[3,0,0]},
                 {'k':[1,1,1],'wave':'cos','amplitude':[1,-1,0]}]
        task = dict(kind='navier_stokes',viscosity='1/5',modes=modes)
        nu,order,w = ns.parse(task)
        exact = ns.diagnostics(w,ns.nonlinear(w,w),nu)
        xyz = self.grid()
        u = np.zeros_like(xyz)
        for mode in modes:
            phase = np.einsum('i,ijkl->jkl',mode['k'],xyz)
            wave = np.sin(phase) if mode['wave']=='sin' else np.cos(phase)
            u += np.array(mode['amplitude'])[:,None,None,None]*wave
        r = periodic_snapshot(u,float(nu))
        for field,value in (('E_mean',Q(exact['energy'])),('Z_mean',Q(exact['enstrophy'])/2),
                            ('P_mean',Q(exact['initial_nonlinear_enstrophy_rate'])/2),
                            ('D_mean',-Q(exact['initial_viscous_enstrophy_rate'])/2)):
            self.assertAlmostEqual(r[field],float(value),places=11, msg=field)
        self.assertNotEqual(r['P_mean'],0)
        opposite = periodic_snapshot(-u,float(nu))
        self.assertAlmostEqual(opposite['P_mean'],-r['P_mean'])
        self.assertAlmostEqual(opposite['D_mean'],r['D_mean'])

    def test_aliasing_divergence_and_nonfinite_rejected(self):
        x,y,z = self.grid()
        zero = np.zeros_like(x)
        for u in (np.array([np.sin(4*y),zero,zero]),np.array([np.sin(x),zero,zero]),
                  np.full((3,12,12,12),np.nan)):
            with self.assertRaises(ValueError):
                periodic_snapshot(u,.1)


class PublicRouteTest(unittest.TestCase):
    def test_worker_bridge_no_claim_or_proof_memory(self):
        root = Path(__file__).resolve().parents[3]
        proposal = {'schema_version':'1.0','action':'execute','user_message':'NS test',
                    'summary':'sample data test','assumptions':[],
                    'task':{'kind':'critical_bound','task':{'sampled_traces':sampled_task()}}}
        with tempfile.TemporaryDirectory() as folder:
            folder = Path(folder)
            request = folder/'request.json'; request.write_text(json.dumps(proposal))
            memory = folder/'proof.sqlite'
            result = subprocess.run([sys.executable,'-B',str(root/'drnas.py'),'--file',str(request),
                                     '--out',str(folder/'runs'),'--memory',str(memory),'--seconds','10'],
                                    capture_output=True,text=True,timeout=20)
            self.assertEqual(result.returncode,0,result.stdout+result.stderr)
            response = json.loads(result.stdout)
            self.assertEqual(response['verdict'],'RESEARCH_ONLY')
            self.assertEqual(response['claims'],[])
            self.assertEqual(response['critical_bound']['interval_source'],'NONE_SAMPLES_ONLY')
            self.assertEqual(response['reason'],'SAMPLED_DATA_ONLY')
            self.assertIn('critical_bound.json',{e['name'] for e in response['evidence']})
            self.assertFalse(memory.exists())


if __name__=='__main__':
    unittest.main()
