"""Scheduling regressions and checkpoint evidence boundaries for ORCH25."""
import copy
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from fractions import Fraction as Q
import ns_sat_autonomous25 as m

if hasattr(sys, 'set_int_max_str_digits'): sys.set_int_max_str_digits(100000)


def record_for_policy_test(engine, choice):
    # Arithmetic-only fixture for planner tests; never exported as evidence.
    row = engine.evaluate(choice['task']); key = row['task_id']
    gain = m.qualified_gain(engine, choice['task'], row, engine.history)
    h = dict(task_id=key, task=choice['task'], parent=choice['parent'], rule=choice['rule'],
             depth=choice['depth'], result=engine.compact(row), gain=gain, elapsed_seconds=1.0)
    engine.history.append(h); engine.used.add(key); engine.rows[key] = row
    return h


class Scheduling(unittest.TestCase):
    def setUp(self):
        self.engine = m.Engine(); self.engine.bootstrap()

    def test_cap_only_progress_is_diagnostic(self):
        engine = self.engine
        seed = next(z['task'] for z in engine.seeds if z['task']['case'] == 'unresolved_remainder')
        row = engine.evaluate(seed)
        child = next(t for rule,t in engine.derive(seed,row) if rule == 'INCREASE_BOOTSTRAP_CAP')
        result = engine.evaluate(child)
        old = m.previous.gain_against(result, [engine.baseline[child['case']]])
        self.assertTrue(old['material'])
        gain = m.qualified_gain(engine, child, result, [])
        self.assertTrue(gain['diagnostic_material'])
        self.assertFalse(gain['material']); self.assertEqual(gain['reward'], '0')

    def test_residual_requires_identical_controls_and_no_worse_growth(self):
        engine = self.engine
        task = copy.deepcopy(next(z['task'] for z in engine.seeds if z['task']['case'] == 'strong_broad_overlap'))
        task['stages'][0].update(mask=(1 << len(engine.sources[task['case']][0]))-1, b='1', a='1/10')
        original = engine.evaluate(task)
        engine.rows[original['task_id']] = original
        history = [dict(task=task, task_id=original['task_id'], result=engine.compact(original))]
        row = copy.deepcopy(original)
        stage = row['failure_stage']; old = original['records'][stage]['stage']
        self.assertGreater(Q(old['F']), 0)
        # Unit fixture: isolate how reward treats a hypothetical exact bound.
        row['records'][stage]['stage']['F'] = str(Q(old['F'])/2)
        gain = m.qualified_gain(engine, task, row, history)
        self.assertEqual(gain['residual_relative'], '1/2')
        row['records'][stage]['stage']['H'] = str(Q(old['H'])+1)
        self.assertEqual(m.qualified_gain(engine, task, row, history)['reward'], '0')
        row['records'][stage]['stage']['H'] = old['H']
        changed = copy.deepcopy(task); changed['stages'][stage]['b'] = str(Q(changed['stages'][stage]['b'])+Q(1,100))
        self.assertEqual(m.qualified_gain(engine, changed, row, history)['reward'], '0')
        # A smaller local F must not hide that this identical schedule had
        # previously reached a later stage (isolated policy boundary fixture).
        later = copy.deepcopy(original); later['failure_stage'] = stage+1
        engine.rows['later-stage-fixture'] = later
        advanced = history+[dict(task=task, task_id='later-stage-fixture', result=dict(engine.compact(original), completed_stages=stage+1))]
        self.assertEqual(m.qualified_gain(engine, task, row, advanced)['reward'], '0')

    def test_every_legal_seed_picard_probe_precedes_learned_ranking(self):
        engine = self.engine
        for _ in engine.seeds:
            record_for_policy_test(engine, engine.pool()[0][0])
        expected = set()
        for seed in engine.seeds:
            task = seed['task']; row = engine.seed_rows[task['case']]
            expected.update(engine.validate(t) for rule,t in engine.derive(task,row) if rule.startswith('PICARD_ORDER_'))
        for _ in expected:
            choice = engine.pool()[0][0]
            self.assertIn(choice['task_id'], expected)
            self.assertTrue(choice['rule'].startswith('PICARD_ORDER_'))
            record_for_policy_test(engine, choice)
        self.assertTrue(expected <= engine.used)
        self.assertEqual(len(engine.history), len(engine.used))
        # Once covered, both unresolved and accepted lanes receive a slot.
        lanes = set()
        for _ in range(6):
            choice = engine.pool()[0][0]
            lanes.add(any(r['status']=='ADMITTED_CONDITIONAL' for r in engine.earlier(choice['task']['case'])))
            record_for_policy_test(engine, choice)
        self.assertEqual(lanes, {True, False})

    def test_arithmetic_panel_is_unchanged(self):
        baseline = m.previous.Engine(); baseline.bootstrap()
        self.assertEqual(self.engine.target_hashes, baseline.target_hashes)
        for seed in self.engine.seeds:
            self.assertEqual(self.engine.evaluate(seed['task']), baseline.evaluate(seed['task']))
        self.assertEqual(sum(r['status']=='ADMITTED_CONDITIONAL' for r in self.engine.baseline.values()), 8)


class NativeCheckpoint(unittest.TestCase):
    def test_original_loader_migration_resume_and_reward_tamper(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp); old = root/'v24'
            subprocess.run([sys.executable, m.previous.__file__, '--out', str(old), '--steps', '3',
                            '--budget-seconds', '90'], check=True, stdout=subprocess.PIPE, text=True)
            original = m.lg.read(old/'memory.json')
            engine = m.Engine(); engine.migrate(old/'memory.json')
            self.assertEqual([h['task_id'] for h in engine.history], [h['task_id'] for h in original['history']])
            self.assertEqual(engine.migration['proof_receipts_imported'], 0)
            self.assertTrue(all(h['graph'] is None for h in engine.history))
            m.iterate(engine, root/'next'); engine.save(root/'memory.json')
            restored = m.Engine(); restored.restore(root/'memory.json')
            self.assertEqual(restored.history, engine.history)
            bad = m.lg.read(root/'memory.json'); bad['history'][-1]['gain']['reward'] = '999'
            m.g.dump(root/'bad.json', bad)
            with self.assertRaises(ValueError): m.Engine().restore(root/'bad.json')
            bad = m.lg.read(root/'memory.json'); bad['operator_sha256'] = 'foreign'
            m.g.dump(root/'bad.json', bad)
            with self.assertRaises(ValueError): m.Engine().restore(root/'bad.json')


if __name__ == '__main__': unittest.main()
