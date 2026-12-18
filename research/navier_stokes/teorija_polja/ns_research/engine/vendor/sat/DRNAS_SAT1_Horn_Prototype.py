#!/usr/bin/env python3
"""DRNAS-SAT1 research prototype: exactly-one backdoor to Horn-SAT.

Independent experiment; does not modify DRNAS-SAT, its PCMAX guard, or CDCL.
Returns SAT only when a complete model satisfies every original CNF clause.
It deliberately never outputs a standard UNSAT claim or proof; exhausted
combinations are reported as EXHAUSTED_NO_MODEL, for research audit only.
This is a brute-force prototype for small extracted backdoors, not a speed claim.
"""
import argparse
import hashlib
import itertools
import json
import random
from pathlib import Path


def read_dimacs(path):
    n = None
    lits, clauses = [], []
    for line in Path(path).read_text('ascii').splitlines():
        line = line.strip()
        if not line or line.startswith('c'):
            continue
        if line.startswith('p '):
            parts = line.split()
            if len(parts) != 4 or parts[1] != 'cnf':
                raise ValueError('expected DIMACS p cnf header')
            n = int(parts[2])
            declared = int(parts[3])
            continue
        if n is None:
            raise ValueError('missing DIMACS header')
        for x in map(int, line.split()):
            if x == 0:
                clauses.append(tuple(lits))
                lits = []
            else:
                if abs(x) > n:
                    raise ValueError('variable exceeds DIMACS header')
                lits.append(x)
    if lits or n is None or len(clauses) != declared:
        raise ValueError('incomplete DIMACS or clause-count mismatch')
    return n, clauses


def extract_groups(clauses):
    """Find disjoint exactly-one groups with explicit pairwise negatives."""
    negative_pairs = {frozenset((-c[0], -c[1])) for c in clauses if len(c) == 2 and c[0] < 0 and c[1] < 0}
    candidates = []
    for c in clauses:
        if len(c) < 2 or len(c) > 128 or any(x <= 0 for x in c) or len(set(c)) != len(c):
            continue
        if all(frozenset(p) in negative_pairs for p in itertools.combinations(c, 2)):
            candidates.append(tuple(sorted(c)))
    used = set()
    groups = []
    for g in sorted(set(candidates)):
        if not used.intersection(g):
            groups.append(g)
            used.update(g)
    return groups, used


def horn_remainder_check(clauses, fixed_vars):
    return all(sum(lit > 0 and lit not in fixed_vars for lit in c) <= 1 for c in clauses)


def horn_complete(n, clauses, fixed):
    """True=1, false=-1 for fixed vars. Compute least model for residual Horn clauses."""
    residual = []
    for c in clauses:
        if any(fixed.get(abs(lit), 0) == (1 if lit > 0 else -1) for lit in c):
            continue
        rest = [lit for lit in c if abs(lit) not in fixed]
        positives = [lit for lit in rest if lit > 0]
        if len(positives) > 1:
            raise ValueError('residual is not Horn')
        head = positives[0] if positives else 0
        negative_vars = frozenset(-lit for lit in rest if lit < 0)
        residual.append((head, negative_vars))
    true_vars = set()
    for _ in range(n + 1):
        updated = False
        for head, antecedents in residual:
            if antecedents.issubset(true_vars):
                if head == 0:
                    return None
                if head not in true_vars:
                    true_vars.add(head)
                    updated = True
        if not updated:
            break
    model = dict(fixed)
    for v in range(1, n + 1):
        if v not in model:
            model[v] = 1 if v in true_vars else -1
    if not all(any(model[abs(lit)] == (1 if lit > 0 else -1) for lit in c) for c in clauses):
        raise RuntimeError('internal full CNF model verification failure')
    return model


def solve(n, clauses, max_candidates=10000):
    groups, group_vars = extract_groups(clauses)
    if not horn_remainder_check(clauses, group_vars):
        return {'status': 'UNSUPPORTED_NON_HORN', 'groups': len(groups)}
    checked = 0
    for chosen in itertools.product(*groups):
        if checked >= max_candidates:
            return {'status': 'UNKNOWN_BUDGET', 'checked': checked, 'groups': len(groups)}
        fixed = {v: -1 for v in group_vars}
        for v in chosen:
            fixed[v] = 1
        checked += 1
        model = horn_complete(n, clauses, fixed)
        if model is not None:
            return {'status': 'SAT_VERIFIED', 'checked': checked, 'groups': len(groups),
                    'selected_group_literals': list(chosen), 'model': model}
    return {'status': 'EXHAUSTED_NO_MODEL', 'checked': checked, 'groups': len(groups),
            'note': 'No standard UNSAT proof emitted; do not report externally as certified UNSAT'}


SAT_TOY = '''p cnf 5 7
1 2 0
-1 -2 0
3 4 0
-3 -4 0
-1 5 0
-4 -5 0
-3 5 0
'''
# Exact synthetic 20-variable, 32-clause PCMAX fixture used by the repo's
# research/pcmax_capacity/integration_tests.py: three jobs [6,6,6], two
# identical machines, makespan 10 => logically UNSAT.
PCMAX_UNSAT_FIXTURE = '''p cnf 20 32
1 2 0
-1 -2 0
3 4 0
-3 -4 0
5 6 0
-5 -6 0
5 -9 7 0
-5 -9 7 0
5 -10 7 0
-5 -10 8 0
3 -11 9 0
-3 -11 10 0
3 -12 10 0
-3 -12 8 0
1 -13 11 0
-1 -13 12 0
13 0
7 0
-8 0
6 -16 14 0
-6 -16 14 0
6 -17 14 0
-6 -17 15 0
4 -18 16 0
-4 -18 17 0
4 -19 17 0
-4 -19 15 0
2 -20 18 0
-2 -20 19 0
20 0
14 0
-15 0
'''


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('cnf', nargs='?', help='Original DIMACS CNF file')
    ap.add_argument('--max-candidates', type=int, default=10000)
    ap.add_argument('--self-test', action='store_true')
    ap.add_argument('--model-out', help='Write satisfying DIMACS assignment when found')
    a = ap.parse_args()
    if a.self_test:
        from tempfile import TemporaryDirectory
        with TemporaryDirectory() as d:
            for name, data in [('sat-toy', SAT_TOY), ('pcmax-unsat-fixture', PCMAX_UNSAT_FIXTURE)]:
                p = Path(d) / (name + '.cnf')
                p.write_text(data)
                n, clauses = read_dimacs(p)
                out = solve(n, clauses)
                if name == 'sat-toy':
                    assert out['status'] == 'SAT_VERIFIED'
                else:
                    assert out['status'] == 'EXHAUSTED_NO_MODEL'
                print(json.dumps({'case': name, 'status': out['status'], 'groups': out['groups'],
                                  'trials': out['checked'], 'selected': out.get('selected_group_literals')}, sort_keys=True))
        # Cross-check against a completely independent Boolean truth-table
        # oracle on deterministic random CNFs with Horn residuals.
        def brute_force(nvars, cs):
            for mask in range(1 << nvars):
                if all(any(bool(mask & (1 << (abs(lit) - 1))) == (lit > 0)
                           for lit in clause) for clause in cs):
                    return True
            return False
        for seed in range(300):
            rng = random.Random(seed)
            group_count = rng.randrange(2, 5)
            nvars = 2 * group_count + rng.randrange(1, 4)
            cs = []
            for g in range(group_count):
                x, y = 2*g + 1, 2*g + 2
                cs += [(x, y), (-x, -y)]
            for _ in range(rng.randrange(0, 16)):
                vs = rng.sample(list(range(1, nvars + 1)),
                                rng.randrange(1, min(nvars, 4) + 1))
                signed = tuple(v if rng.random() < .5 else -v for v in vs)
                if sum(v > 0 and v > 2*group_count for v in signed) <= 1:
                    cs.append(signed)
            actual = solve(nvars, cs, 1000)
            assert actual['status'] in ('SAT_VERIFIED', 'EXHAUSTED_NO_MODEL')
            assert (actual['status'] == 'SAT_VERIFIED') == brute_force(nvars, cs), seed
        print('PASS: 300 random Horn-backdoor CNFs match independent exhaustive truth-table oracle')
        return
    if not a.cnf:
        ap.error('supply DIMACS file or --self-test')
    n, clauses = read_dimacs(a.cnf)
    out = solve(n, clauses, a.max_candidates)
    model = out.pop('model', None)
    out.update({'source_sha256': hashlib.sha256(Path(a.cnf).read_bytes()).hexdigest(),
                'nvars': n, 'nclauses': len(clauses)})
    if model is not None and a.model_out:
        Path(a.model_out).write_text('s SATISFIABLE\nv ' + ' '.join(str(model[v] * v) for v in range(1, n + 1)) + ' 0\n')
        out['model_file'] = a.model_out
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
