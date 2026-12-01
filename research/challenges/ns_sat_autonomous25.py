#!/usr/bin/env python3
"""ORCH25: fair nonlinear coverage and evidence-qualified scheduling reward.

Same exact arithmetic/operators as ORCH24. Search policy is not PDE evidence.
"""
import argparse
import collections
import copy
import json
import math
import sys
import time
from fractions import Fraction as Q
from pathlib import Path
import ns_sat_autonomous24 as previous

g, lg, require = previous.g, previous.lg, previous.require
prior = previous.prior
SCHEMA = 'DRNAS_NS_AUTONOMOUS_MEMORY25_V1'
POLICIES = ('fixed', 'adaptive', 'balanced')


def signature(task):
    """Only the reference method may differ in a residual comparison."""
    task = copy.deepcopy(task)
    for stage in task['stages']:
        stage.pop('method')
    return prior.fingerprint(task)


def qualified_gain(engine, task, row, history):
    name = task['case']
    earlier = [engine.baseline[name]] + [h['result'] for h in history if h['task']['case'] == name]
    gain = previous.gain_against(row, earlier)
    gain.update(diagnostic_material=gain['material'], residual_relative='0')
    if engine.policy != 'balanced':
        return gain
    # Clock improvement/new admission has an actual accepted consequence.
    if row['admitted']:
        return gain
    gain.update(material=False, reward='0')
    if any(r['status'] == 'ADMITTED_CONDITIONAL' for r in earlier):
        return gain
    stage = row['failure_stage']
    candidates = [(z['task'], engine.seed_rows[z['task']['case']]) for z in engine.seeds if z['task']['case'] == name]
    candidates += [(h['task'], engine.rows[h['task_id']]) for h in history if h['task']['case'] == name]
    values = []
    current = row['records'][stage]['stage']
    for old_task, old_row in candidates:
        if signature(old_task) != signature(task):
            continue
        if old_row['failure_stage'] is not None and old_row['failure_stage'] > stage:
            return gain  # Do not reward a regression to an earlier failed stage.
        if old_row['failure_stage'] != stage:
            continue
        old = old_row['records'][stage]['stage']
        # Do not reward a smaller residual purchased by worse carried error,
        # amplification or smaller remaining dissipation reserve.
        if (Q(current['epsilon']) <= Q(old['epsilon']) and
                Q(current['H']) <= Q(old['H']) and Q(current['c']) >= Q(old['c'])):
            values.append(Q(old['F']))
    if values and min(values) > 0:
        delta = max(Q(0), (min(values)-Q(current['F']))/min(values))
        gain['residual_relative'] = str(delta)
        if delta >= previous.MATERIAL:
            gain.update(material=True, reward=str(delta))
    return gain


class Engine(previous.Engine):
    def __init__(self, policy='balanced'):
        require(policy in POLICIES, 'unknown scheduling policy')
        super().__init__('fixed' if policy == 'fixed' else 'adaptive')
        self.policy = policy
        self.operator_sha = prior.fingerprint([self.operator_sha, lg.sha(Path(__file__))])
        self.seed_rows = {}

    def set_baseline(self):
        super().set_baseline()
        self.seed_rows = {z['task']['case']: self.evaluate(z['task']) for z in self.seeds}

    def pool(self):
        ranked, seeds, feedback = super().pool()
        if seeds or self.policy != 'balanced':
            return ranked, seeds, feedback
        by_id = {z['task_id']: z for z in feedback}
        probes = []
        # Cold-start coverage of BOTH finite nonlinear orders on EVERY original
        # descriptor where they are legal. No case-specific winner is encoded.
        for seed in self.seeds:
            name = seed['task']['case']
            for rule, task in self.derive(seed['task'], self.seed_rows[name]):
                key = self.validate(task)
                if rule.startswith('PICARD_ORDER_') and key in by_id:
                    probes.append(by_id[key])
        counts = collections.Counter(h['task']['case'] for h in self.history)
        pair_counts = collections.Counter((h['task']['case'], h['rule']) for h in self.history)
        if probes:
            ranked = sorted(probes, key=lambda z: (counts[z['task']['case']], z['task']['case'], z['rule'], z['task_id']))
            return ranked[:16], seeds, feedback
        solved = {name for name in self.targets if any(r['status'] == 'ADMITTED_CONDITIONAL' for r in self.earlier(name))}
        stats = {}
        for h in self.history:
            if h.get('elapsed_seconds') is None or h['parent'] is None:
                continue
            key = (h['rule'], self.rows[h['parent']]['reason'])
            reward, cost, n = stats.get(key, (Q(0), Q(0), 0))
            stats[key] = (reward+Q(h['gain']['reward']), cost+Q(str(h['elapsed_seconds'])), n+1)
        # Persistent 1/3 shares: unresolved, accepted-clock optimization, fair
        # exploration. An empty lane lends its slot to the full legal frontier.
        lane = sum(h['parent'] is not None for h in self.history) % 3
        eligible = [z for z in feedback if (z['task']['case'] in solved) == (lane == 1)] if lane < 2 else feedback
        eligible = eligible or feedback
        def score(z):
            name = z['task']['case']
            reward, cost, n = stats.get((z['rule'], self.rows[z['parent']]['reason']), (Q(0), Q(0), 0))
            utility = reward/max(cost, Q(1, 1000)) + Q(1, n+1)
            if lane == 2:
                return (pair_counts[(name, z['rule'])], counts[name], z['depth'], z['task_id'])
            return (-utility, pair_counts[(name, z['rule'])], counts[name], z['depth'], z['task_id'])
        return sorted(eligible, key=score)[:16], seeds, feedback

    def save(self, path):
        super().save(path)
        mem = lg.read(path); mem['schema'] = SCHEMA
        g.dump(path, mem)

    def restore(self, path):
        mem = lg.read(path)
        require(mem['schema'] == SCHEMA and mem['goal'] == prior.GOAL and
                mem['operator_sha256'] == self.operator_sha and mem['target_hashes'] == self.target_hashes and
                mem['policy'] == self.policy, 'memory revision, policy or descriptor mismatch; explicit migration required')
        self.seeds = mem['seeds']; self.set_baseline(); self.migration = mem.get('migration')
        self.restore_history(mem['history'], legacy=False)

    def restore_history(self, entries, legacy):
        require(len(entries) <= prior.MAX_HISTORY, 'memory budget exceeded')
        seed_ids = {self.validate(z['task']) for z in self.seeds}
        for original in entries:
            h = copy.deepcopy(original); task = h['task']; key = self.validate(task)
            require(key == h['task_id'] and key not in self.used, 'duplicate history')
            if h['parent'] is None:
                require(key in seed_ids and h['depth'] == 0 and h['rule'] == 'SEED_ORCH22', 'foreign seed')
            else:
                parent = next((p for p in self.history if p['task_id'] == h['parent']), None)
                require(parent is not None and h['depth'] == parent['depth']+1 <= prior.MAX_DEPTH, 'foreign parent')
                require((h['rule'], task) in self.derive(parent['task'], self.rows[parent['task_id']]), 'illegal derivation')
            row = self.evaluate(task)
            require(self.compact(row) == h['result'] and h['native_admission'] == ('SAT' if row['admitted'] else 'UNSAT'), 'saved arithmetic drift')
            gain = qualified_gain(self, task, row, self.history)
            if legacy:
                h.update(gain=gain, elapsed_seconds=None, graph=None, legacy_scheduling_only=True)
            else:
                require(h['gain'] == gain, 'saved utility drift')
                elapsed = h['elapsed_seconds']
                require(elapsed is None or (type(elapsed) in (float, int) and math.isfinite(elapsed) and 0 <= elapsed <= 86400), 'invalid scheduling cost')
            self.history.append(h); self.used.add(key); self.rows[key] = row

    def migrate(self, path):
        mem = lg.read(path)
        require(mem['schema'] in (prior.SCHEMA, previous.SCHEMA), 'unsupported migration')
        legacy = prior.Engine() if mem['schema'] == prior.SCHEMA else previous.Engine(mem['policy'])
        legacy.restore(path)  # Original checker first, including its reward.
        self.seeds = legacy.seeds; self.set_baseline()
        self.restore_history(legacy.history, legacy=True)
        self.migration = dict(from_schema=mem['schema'], source_sha256=lg.sha(path),
                              revalidated_entries=len(legacy.history), proof_receipts_imported=0)


def iterate(engine, out, seconds=10):
    # Reuse the unchanged native admission, independent arithmetic and scoped
    # proof path. Replace only the explicitly untrusted scheduling reward.
    started = time.monotonic()
    entry = previous.iterate(engine, out, seconds)
    if entry is None:
        return None
    row = engine.rows[entry['task_id']]
    entry['gain'] = qualified_gain(engine, entry['task'], row, engine.history[:-1])
    entry['elapsed_seconds'] = round(time.monotonic()-started, 9)
    g.dump(out/'result.json', entry)
    print('NS_ORCH25_REWARD', json.dumps(dict(iteration=len(engine.history), case=entry['task']['case'],
          rule=entry['rule'], gain=entry['gain'])), flush=True)
    return entry


def run(out, steps=48, budget=180, policy='balanced', checkpoint=None, migrate=False):
    started = time.monotonic(); out.mkdir(parents=True, exist_ok=False)
    engine = Engine(policy)
    if checkpoint:
        if migrate: engine.migrate(checkpoint)
        else: engine.restore(checkpoint)
    else: engine.bootstrap()
    before = len(engine.history); added = []; stop = 'ITERATION_BUDGET'
    for _ in range(steps):
        if time.monotonic()-started >= budget: stop = 'WALL_BUDGET'; break
        if len(engine.history) >= prior.MAX_HISTORY: stop = 'MEMORY_LIMIT_REVIEW'; break
        entry = iterate(engine, out/('iteration_%05d' % (len(engine.history)+1)))
        if entry is None: stop = 'FRONTIER_EXHAUSTED'; break
        added.append(entry); engine.save(out/'memory.json')
    engine.save(out/'memory.json')
    result = previous.summary(engine, added, before, time.monotonic()-started, stop)
    result.update(schema='DRNAS_NS_AUTONOMY25_METRICS', operator_sha256=engine.operator_sha,
                  iteration_budget=steps, wall_budget_seconds=budget, migration=engine.migration,
                  diagnostic_events=sum(e['gain']['diagnostic_material'] for e in added),
                  material_residual_events=sum(Q(e['gain']['residual_relative']) >= previous.MATERIAL for e in added),
                  reward_comparability='Use new_admitted_cases and exact best_by_case clocks across policies; diagnostic rewards differ by policy.')
    g.dump(out/'summary.json', result)
    print('NS_ORCH25_SUMMARY', json.dumps({k:v for k,v in result.items() if k not in ('best_by_case','obligations','rule_yield')}), flush=True)
    return result


def main():
    if hasattr(sys, 'set_int_max_str_digits'): sys.set_int_max_str_digits(100000)
    previous.nonlinear.check_symbols()
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out', type=Path, required=True); p.add_argument('--prior', type=Path)
    p.add_argument('--migrate', action='store_true'); p.add_argument('--benchmark', action='store_true')
    p.add_argument('--steps', type=int, default=48); p.add_argument('--budget-seconds', type=float, default=180)
    p.add_argument('--policy', choices=POLICIES, default='balanced')
    a = p.parse_args(); require(1 <= a.steps <= 256 and 1 <= a.budget_seconds <= 3600, 'invalid budget')
    require(not a.migrate or a.prior is not None, 'migration requires checkpoint')
    if a.benchmark:
        require(a.prior is None and not a.migrate, 'comparison requires fresh identical seeds')
        a.out.mkdir(parents=True, exist_ok=False)
        results = {policy: run(a.out/policy, a.steps, a.budget_seconds, policy) for policy in POLICIES}
        require(len({r['operator_sha256'] for r in results.values()}) == 1, 'source drift')
        g.dump(a.out/'comparison.json', dict(schema='DRNAS_NS_AUTONOMY25_COMPARISON', results=results,
                 holdout=False, claim='development panel; no general speedup or PDE theorem', universal_regularity='UNKNOWN'))
    else:
        run(a.out, a.steps, a.budget_seconds, a.policy, a.prior, a.migrate)


if __name__ == '__main__': main()
