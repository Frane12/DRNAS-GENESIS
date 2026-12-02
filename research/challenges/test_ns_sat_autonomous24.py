"""Boundary and evidence tests for integrated autonomous research."""
import copy
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from fractions import Fraction as Q
import ns_sat_autonomous24 as m

if hasattr(sys,'set_int_max_str_digits'): sys.set_int_max_str_digits(100000)

class AutonomyEvidence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.engine=m.Engine();cls.engine.bootstrap()

    def test_baseline_is_unchanged(self):
        self.assertEqual(len(self.engine.baseline),13)
        self.assertEqual(sum(r['status']=='ADMITTED_CONDITIONAL' for r in self.engine.baseline.values()),8)
        for seed in self.engine.seeds:
            task=seed['task']
            self.assertEqual(m.prior.Engine.compact(self.engine.evaluate(task)),
                             m.prior.Engine.compact(m.prior.Engine().evaluate(task)))

    def test_tiny_gains_do_not_earn_priority(self):
        earlier=[dict(status='ADMITTED_CONDITIONAL',clock='8')]
        row=dict(admitted=True,clock=str(Q(8)-Q(1,10**29)))
        gain=m.gain_against(row,earlier)
        self.assertGreater(Q(gain['clock_relative']),0)
        self.assertFalse(gain['material']);self.assertEqual(gain['reward'],'0')
        row['clock']='7'
        self.assertTrue(m.gain_against(row,earlier)['material'])
        # Repeating the same useful result does not earn the same reward again.
        self.assertEqual(m.gain_against(row,earlier+[dict(status='ADMITTED_CONDITIONAL',clock='7')])['reward'],'0')

    def test_unknown_progress_cannot_hide_earlier_failure(self):
        earlier=[dict(status='UNKNOWN_CATALOG',failure_stage=1,completed_stages=1,failure_ratio='3',clock=None)]
        row=dict(admitted=False,failure_stage=0,completed_stages=0,failure_ratio='2')
        self.assertFalse(m.gain_against(row,earlier)['material'])
        row.update(failure_stage=1,completed_stages=1)
        self.assertEqual(m.gain_against(row,earlier)['gap_relative'],'1/2')

    def test_nonlinear_handoff_carries_correction_and_has_scoped_proof(self):
        engine=self.engine;name='small_mixed_control';atoms,tau,raw,pairs=engine.sources[name]
        found=None
        for spec in m.temporal.specs(atoms):
            if spec[0]!='handoff' or not spec[1]:continue
            row=m.nonlinear.candidate(atoms,tau,pairs,spec,1)
            if row['admitted'] and Q(row['removed_correction_cap'])>0:
                found=(spec,row);break
        self.assertIsNotNone(found);spec,expected=found
        task=engine.from_spec(name,spec);task['stages'][0]['method']='picard1'
        actual=engine.evaluate(task)
        self.assertTrue(actual['admitted']);self.assertEqual(actual['clock'],expected['clock'])
        handoff=actual['records'][1]
        self.assertEqual(handoff['stage']['epsilon'],expected['carried_epsilon'])
        self.assertGreater(Q(handoff['removed_correction_cap']),0)
        bad=copy.deepcopy(expected);bad['removed_correction_cap']='0'
        with self.assertRaises(ValueError):m.nonlinear.audit(atoms,tau,pairs,spec,1,bad)
        with tempfile.TemporaryDirectory() as tmp:
            graph=m.proof(Path(tmp)/'proof',task,actual,dict(test=True),10)
            self.assertEqual(graph['entailed'],3);self.assertEqual(graph['unknown'],2)
        bad=copy.deepcopy(task);bad['stages'][1]['method']='picard1'
        with self.assertRaises(ValueError):engine.validate(bad)

    def test_migration_resume_and_tamper(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);old=root/'old'
            subprocess.run([sys.executable,str(Path(m.prior.__file__)), '--out',str(old),'--steps','3'],
                           check=True,stdout=subprocess.PIPE,text=True)
            engine=m.Engine();engine.migrate23(old/'memory.json')
            self.assertEqual(len(engine.history),3)
            self.assertEqual(engine.migration['proof_receipts_imported'],0)
            self.assertTrue(all(h['graph'] is None for h in engine.history))
            m.iterate(engine,root/'next',10);engine.save(root/'memory.json')
            restored=m.Engine();restored.restore(root/'memory.json')
            self.assertEqual(restored.history,engine.history)
            self.assertEqual(len(restored.used),4)
            mem=m.lg.read(root/'memory.json')
            mem['history'][-1]['gain']['reward']='999'
            m.g.dump(root/'bad.json',mem)
            with self.assertRaises(ValueError):m.Engine().restore(root/'bad.json')
            mem=m.lg.read(root/'memory.json');mem['operator_sha256']='foreign'
            m.g.dump(root/'bad.json',mem)
            with self.assertRaises(ValueError):m.Engine().restore(root/'bad.json')

    def test_measured_yield_changes_choice_and_exploration_remains(self):
        # Actual candidate generation; compare the ranking under recorded costs.
        engine=m.Engine();engine.bootstrap()
        for seed in engine.seeds:
            row=engine.evaluate(seed['task']);key=row['task_id']
            engine.rows[key]=row;engine.used.add(key)
            engine.history.append(dict(task_id=key,task=seed['task'],result=engine.compact(row),
              parent=None,depth=0,rule='SEED_ORCH22',elapsed_seconds=None))
        pool,_,_=engine.pool();chosen=pool[0]
        key=chosen['task_id'];row=engine.evaluate(chosen['task'])
        context=engine.rows[chosen['parent']]['reason']
        engine.history.append(dict(task_id=key,task=chosen['task'],result=engine.compact(row),
              parent=chosen['parent'],depth=chosen['depth'],rule=chosen['rule'],
              elapsed_seconds=1.0,gain=dict(reward='0')))
        engine.rows[key]=row;engine.used.add(key)
        next_choice=engine.pool()[0][0]
        next_context=engine.rows[next_choice['parent']]['reason']
        self.assertNotEqual((next_choice['rule'],next_context),(chosen['rule'],context))
        self.assertNotEqual(next_choice['task_id'],key)

if __name__=='__main__':unittest.main()
