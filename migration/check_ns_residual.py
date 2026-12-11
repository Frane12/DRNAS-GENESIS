#!/usr/bin/env python3
"""Independent failure, continuation and public-entrypoint controls."""
from copy import deepcopy
from fractions import Fraction as Q
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
import importlib.util
import hashlib

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'runtime/core'))
from integration.runtime import Budget, digest
from integration.controller import Controller
from integration.ns_residual_audit import audit
from integration.ns_residual_contract import validate


def task(**changes):
    value = {"kind":"ns_residual", "viscosity":"1", "initial_error":"1/100",
             "source":{"id":"scalar-validation-control", "sha256":"a"*64,"domain":"SCALAR_CONTROL","norms":"full_chi_euclidean"},
             "segments":[{"duration":"1", "m2":["1/2"],"f":["1/1000"],"g1":["1"],"jump":"0"}],"max_halvings":8}
    value.update(changes);return value


class ResidualTests(unittest.TestCase):
    def setUp(self):
        d=TemporaryDirectory();self.addCleanup(d.cleanup);self.out=Path(d.name)

    def run_task(self,t):
        r=Controller(self.out).run(t,Budget(20))
        self.assertNotEqual(r.get('reason'),'ERROR',r)
        return r

    def test_exact_zero_reference_and_no_false_theorem(self):
        t=task(initial_error='0');t['segments'][0].update(m2=['0'],f=['0'])
        r=self.run_task(t);d=r['ns_residual']
        self.assertEqual(d['outcome'],'CONDITIONAL_ENVELOPE')
        self.assertEqual(Q(d['error_upper']),0)
        self.assertEqual(Q(d['integrated_error_chi1_upper']),0)
        self.assertEqual(d['continuum_R3'],'UNKNOWN');self.assertEqual(r['verified_claims'],[])
        self.assertEqual(r['memory']['write'],'NOT_STORED')

    def test_adaptive_split_and_restart(self):
        t=task();t['segments'][0]['m2']=['1']
        first=self.run_task(t);d=first['ns_residual']
        self.assertEqual(d['outcome'],'CONDITIONAL_ENVELOPE')
        self.assertGreater(d['accepted_steps'],1)
        again=self.run_task(t)['ns_residual']
        self.assertEqual(again['attempts_this_call'],0)
        self.assertEqual(d['error_upper'],again['error_upper'])
        self.assertEqual(again['reused_steps'],d['accepted_steps'])

    def test_reference_jump_and_accumulation(self):
        seg={'duration':'1','m2':['0'],'f':['1/100'],'g1':['0'],'jump':'1/100'}
        t=task(segments=[seg,deepcopy(seg)])
        r=self.run_task(t)['ns_residual']
        self.assertEqual(Q(r['error_upper']),Q(5,100))
        self.assertEqual(Q(r['integrated_error_chi1_upper']),Q(1,5))

    def test_failed_bound_retains_checked_prefix(self):
        t=task();t['segments'].append(dict(t['segments'][0],jump='2'))
        d=self.run_task(t)['ns_residual']
        self.assertEqual(d['outcome'],'BOUND_INSUFFICIENT')
        self.assertEqual(d['segment'],1);self.assertEqual(d['time_covered'],'1')
        self.assertEqual(d['continuum_R3'],'UNKNOWN')

    def test_no_reset_in_forged_cache(self):
        t=task();r=self.run_task(t);path=Path(r['ns_residual']['checkpoint'])
        state=json.loads(path.read_text());state['certificate']['rows'][-1]['error_upper']='0'
        path.write_text(json.dumps(state))
        new=self.run_task(t)['ns_residual']
        self.assertTrue(new['rejected_checkpoint']);self.assertGreater(Q(new['error_upper']),0)

    def test_auditor_rejects_mutations(self):
        t=task();r=self.run_task(t)
        cert=json.loads((Path(r['work'])/'residual_certificate.json').read_text())
        for field,value in [('exp_upper','1'),('lo','1/2'),('hi','2'),('error_upper','0'),('barrier','1'),('delta','0'),('segment',1),('error_upper','1e9999999999')]:
            c=deepcopy(cert);c['rows'][0][field]=value
            with self.subTest(field=field),self.assertRaises(ValueError):audit(t,c,Budget(5))
        c=deepcopy(cert);c['task_sha256']='b'*64
        with self.assertRaises(ValueError):audit(t,c,Budget(5))

    def test_no_dividing_integral_as_pointwise_data(self):
        t=task();t['segments'][0]['f']=['0','3']
        d=self.run_task(t)['ns_residual']
        self.assertEqual(d['outcome'],'BOUND_INSUFFICIENT')
        self.assertLess(Q(d['time_covered']),1)

    def test_bad_input_and_domain_rejected(self):
        for mutate in [lambda t:t.update(viscosity=0.1),lambda t:t.update(viscosity=True),lambda t:t.update(max_halvings=13),lambda t:t['source'].update(norms='truncated'),lambda t:t['segments'][0].update(f=['-1']),lambda t:t['segments'][0].update(duration='1/0')]:
            t=task();mutate(t)
            with self.assertRaises(ValueError):validate(t)

    def test_shared_deadline(self):
        r=Controller(self.out).run(task(),Budget(.000001))
        self.assertEqual(r['reason'],'GLOBAL_TIMEOUT');self.assertEqual(r['verified_claims'],[])

    def test_worker_lock(self):
        from integration.ns_checkpoint import worker
        t=task()
        with worker(self.out,t,'ns_residual'):
            r=self.run_task(t)
            self.assertEqual(r['ns_residual']['outcome'],'IN_PROGRESS')
            self.assertEqual(r['verified_claims'],[])

    def test_reference_cache_identity_and_stagnation(self):
        path=ROOT/'research/navier_stokes/teorija_polja/evidence/CORE-FLUID01/continue.py'
        spec=importlib.util.spec_from_file_location('fluid_continuation',path)
        module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
        baseline=json.loads((ROOT/'runtime/developer_kit/examples/ns_fluid_frontier.json').read_text())['task']['tasks'][3]
        self.assertEqual(module.checked_task(baseline,0,digest),baseline)
        baseline['segments'][0]['f']=['0']
        with self.assertRaises(ValueError):module.checked_task(baseline,0,digest)
        cycles=[{'result':{'time_covered':x}} for x in ['1/20','1001/20000','1002/20000']]
        self.assertTrue(module.stalled(cycles));self.assertFalse(module.stalled(cycles[:2]))

    def test_invalid_reference_fails_automation(self):
        source=ROOT/'research/navier_stokes/teorija_polja/evidence/CORE-FLUID01'
        sha=hashlib.sha256(b''.join((source/n).read_bytes() for n in ['build_cases.py','gnd11_reference.py'])).hexdigest()
        fake=task();folder=self.out/'fluid_references';folder.mkdir()
        (folder/'level_1.json').write_text(json.dumps({'generator_sha256':sha,'task_sha256':digest(fake),'task':fake}))
        run=subprocess.run([sys.executable,str(source/'continue.py'),'--out',str(self.out),'--seconds','20'],capture_output=True,text=True,timeout=25)
        self.assertEqual(run.returncode,1,run.stderr+run.stdout)
        self.assertEqual(json.loads(run.stdout)['status'],'INVALID_REFERENCE')

    def test_spatial_fallback_and_provenance(self):
        from integration.runtime import execute
        source=ROOT/'research/navier_stokes/teorija_polja/evidence/CORE-FLUID01'
        sys.path.insert(0,str(source))
        try:
            import spatial
            spec=importlib.util.spec_from_file_location('fluid_spatial_continuation',source/'continue.py')
            module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
            checkpoint=self.out/'spatial-checkpoint.json'
            summary={'cycles':[{'result':{'time_covered':'1161/20480'}}]}
            module.try_spatial(self.out,checkpoint,summary,Controller(self.out),Budget(210),execute,digest)
            self.assertEqual(len(summary['cycles']),2,summary)
            row=summary['cycles'][-1]
            self.assertEqual(row['cutoff'],3)
            self.assertIn(row['result']['outcome'],('CONDITIONAL_ENVELOPE','BOUND_INSUFFICIENT','STEP_LIMIT'))
            self.assertEqual(row['result']['source_domain'],'T3')
            self.assertEqual(row['result']['continuum_R3'],'UNKNOWN')
            evidence=json.loads((self.out/'fluid_references/spatial_3.json').read_text())
            self.assertEqual(digest(evidence['task']),row['task_sha256'])
            ref=evidence['reference']
            self.assertTrue(any(max(map(abs,map(int,k.split(','))))==3
                                for seg in ref['reference'] for a in seg for k in a))
            ref['reference'][0][0]={}
            with self.assertRaises(ValueError):
                spatial.verify_reference(ref,3,4)
            self.assertEqual(module.spatial_cursor(checkpoint),3)
            module.write(checkpoint,summary)
            self.assertEqual(module.spatial_cursor(checkpoint),summary['spatial_cursor'])
            module.write(checkpoint,{'spatial_cursor':99})
            self.assertEqual(module.spatial_cursor(checkpoint),3)
            print('SPATIAL_TRIAL',json.dumps({'status':summary['status'],
                  'time_covered':row['result']['time_covered'],
                  'outcome':row['result']['outcome'],
                  'baseline':'1161/20480',
                  'error_upper':row['result']['error_upper']}),flush=True)
        finally:
            sys.path.remove(str(source))

    def test_public_bridge(self):
        p={'schema_version':'1.0','action':'execute','user_message':'Residual control','summary':'Conditional scalar bound','assumptions':['Full norm enclosures supplied; no PDE admission.'],'task':task()}
        r=subprocess.run([sys.executable,str(ROOT/'drnas.py'),'--out',str(self.out),'--seconds','20','--',json.dumps(p)],capture_output=True,text=True,timeout=25)
        self.assertEqual(r.returncode,0,r.stderr+r.stdout)
        d=json.loads(r.stdout);self.assertEqual(d['verdict'],'CONDITIONAL_ENVELOPE');self.assertEqual(d['claims'],[])


if __name__=='__main__':unittest.main()
