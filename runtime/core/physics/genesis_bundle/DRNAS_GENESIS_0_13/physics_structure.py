"""PCMAX-inspired source-bound affine reasoning (experimental)."""
from fractions import Fraction as Q
import hashlib
import json


def rational(x):
    if type(x) not in (int, str, Q):
        raise ValueError("Use exact integers or rational strings, not floats")
    return Q(x)


def canonical(rows):
    # Each row is {a: {variable: coefficient}, b: rhs, sense: <= or =}.
    out = []
    for r in rows:
        if r['sense'] not in ('<=', '='):
            raise ValueError('Unsupported premise')
        a = {k: str(rational(v)) for k, v in sorted(r['a'].items()) if rational(v)}
        out.append({'a': a, 'b': str(rational(r['b'])), 'sense': r['sense']})
    return out


def digest(rows):
    return hashlib.sha256(json.dumps(canonical(rows), sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def weighted(rows, weights):
    rows = canonical(rows)
    if len(rows) != len(weights):
        raise ValueError('Multiplier count')
    a, b = {}, Q(0)
    for r, raw in zip(rows, weights):
        w = rational(raw)
        if w < 0 and r['sense'] != '=':
            raise ValueError('Negative inequality multiplier')
        for k, v in r['a'].items():
            a[k] = a.get(k, Q(0)) + w * Q(v)
        b += w * Q(r['b'])
    return {k: str(v) for k, v in sorted(a.items()) if v}, str(b)


def verify(rows, cert):
    """Exact checker: no numerical optimizer, no trusted detector output."""
    try:
        if cert['source_sha256'] != digest(rows):
            return False
        a, b = weighted(rows, cert['weights'])
        if cert['kind'] == 'contradiction':
            return not a and Q(b) < 0
        if cert['kind'] == 'identity':
            return bool(a) and all(r['sense'] == '=' or not Q(w) for r, w in zip(rows, cert['weights'])) and a == cert['a'] and b == cert['b']
        return False
    except (ValueError, KeyError, TypeError, ZeroDivisionError):
        return False


def components(rows):
    """Partition premise incidence graph; disconnected blocks cannot interact."""
    rows = canonical(rows)
    by_var = {}
    for i, r in enumerate(rows):
        for k in r['a']:
            by_var.setdefault(k, []).append(i)
    unseen, blocks = set(range(len(rows))), []
    while unseen:
        queue = [min(unseen)]
        unseen.remove(queue[0])
        block, seen_vars = [], set()
        while queue:
            i = queue.pop()
            block.append(i)
            for k in set(rows[i]['a']) - seen_vars:
                seen_vars.add(k)
                for j in by_var[k]:
                    if j in unseen:
                        unseen.remove(j)
                        queue.append(j)
        blocks.append(sorted(block))
    return blocks


def discover(rows):
    """Search per block for a Farkas contradiction; return UNKNOWN if none checks."""
    from scipy.optimize import linprog
    from sympy import Matrix, Rational, linsolve, zeros
    rows = canonical(rows)
    blocks = components(rows)
    for block in blocks:
        # Split equality into two inequalities; exact source multipliers may be signed.
        expanded = [(i, s) for i in block for s in ((1, -1) if rows[i]['sense'] == '=' else (1,))]
        names = sorted({k for i in block for k in rows[i]['a']})
        mat = [[s * Q(rows[i]['a'].get(k, '0')) for i, s in expanded] for k in names]
        mat.append([Q(1)] * len(expanded))
        rhs = [0] * len(names) + [1]
        costs = [s * Q(rows[i]['b']) for i, s in expanded]
        sol = linprog([float(c) for c in costs], A_eq=[[float(v) for v in r] for r in mat], b_eq=rhs, bounds=(0, None), method='highs')
        if not sol.success or sol.fun >= 0:
            continue
        candidates = [[Q(float(x)).limit_denominator(d) for x in sol.x] for d in (1000, 1000000)]
        support = [j for j, v in enumerate(sol.x) if v > 0]
        if support:
            m = Matrix([[Rational(mat[k][j].numerator, mat[k][j].denominator) for j in support] for k in range(len(mat))])
            exact = linsolve((m, Matrix(rhs)))
            for vector in exact:
                if not any(v.free_symbols for v in vector) and all(v >= 0 for v in vector):
                    full = [Q(0)] * len(expanded)
                    for j, v in zip(support, vector):
                        full[j] = Q(str(v))
                    candidates.append(full)
        for vector in candidates:
            if any(v < 0 for v in vector):
                continue
            weights = [Q(0)] * len(rows)
            for (i, s), v in zip(expanded, vector):
                weights[i] += s * v
            cert = {'kind': 'contradiction', 'source_sha256': digest(rows), 'weights': list(map(str, weights))}
            if verify(rows, cert):
                return {'status': 'INCONSISTENT', 'certificate': cert, 'blocks': blocks}
    return {'status': 'UNKNOWN', 'blocks': blocks}


def balances(rows):
    """Identify opposite-sign shared variables and cancel them in equality rows."""
    from sympy import Matrix, Rational
    rows = canonical(rows)
    ids = [i for i, r in enumerate(rows) if r['sense'] == '=']
    if len(ids) < 2:
        return []
    names = sorted({k for i in ids for k in rows[i]['a']})
    columns = {k: [Q(rows[i]['a'].get(k, '0')) for i in ids] for k in names}
    internal = [k for k, col in columns.items() if len([v for v in col if v]) == 2 and min(col) < 0 < max(col)]
    if not internal:
        return []
    matrix = Matrix([[Rational(v.numerator, v.denominator) for v in columns[k]] for k in internal])
    out = []
    for vector in matrix.nullspace():
        if sum(bool(v) for v in vector) < 2:
            continue
        weights = ['0'] * len(rows)
        for i, v in zip(ids, vector):
            weights[i] = str(v)
        a, b = weighted(rows, weights)
        cert = {'kind': 'identity', 'source_sha256': digest(rows), 'weights': weights, 'a': a, 'b': b}
        if verify(rows, cert):
            out.append(cert)
    return out
