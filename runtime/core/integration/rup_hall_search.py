"""ATLAS18 subset-Hall search adapted from DRNAS-SAT bff0f9fc5b36."""

from collections import Counter, defaultdict, deque
from itertools import combinations

from .rup_hall_audit import FORMAT, MAX_CLAUSES, MAX_SELECTORS, MAX_VARIABLES, parse
from hashlib import sha256


MAX_FACTS = 1400


def demand_sets(positive, check):
    frequency = Counter(map(len, positive))
    orders = (
        lambda row: (-frequency[len(row)], -len(row), row),
        lambda row: (-len(row), row),
        lambda row: (len(row), row),
    )
    seen = set()
    for order in orders:
        chosen, used = [], set()
        for group in sorted(positive, key=order):
            check()
            if len(used) + len(group) <= MAX_SELECTORS and used.isdisjoint(group):
                used.update(group)
                chosen.append(group)
        signature = tuple(sorted(chosen))
        if len(chosen) >= 3 and signature not in seen:
            seen.add(signature)
            yield chosen, used


def proven_mutexes(n, clauses, selected, original, check):
    occurrence = defaultdict(list)
    units = []
    for clause in clauses:
        if len(clause) == 1:
            units.append(next(iter(clause)))
        for literal in clause:
            occurrence[-literal].append(clause)

    def propagate(assumption):
        assigned = [0] * (n + 1)
        queue = deque([*units, assumption])
        while queue:
            check()
            literal = queue.popleft()
            variable, sign = abs(literal), 1 if literal > 0 else -1
            if assigned[variable]:
                if assigned[variable] != sign:
                    return None
                continue
            assigned[variable] = sign
            for clause in occurrence[literal]:
                undecided = []
                satisfied = False
                for other in clause:
                    value = assigned[abs(other)]
                    if not value:
                        undecided.append(other)
                    elif value == (1 if other > 0 else -1):
                        satisfied = True
                        break
                if satisfied:
                    continue
                if not undecided:
                    return None
                if len(undecided) == 1:
                    queue.append(undecided[0])
        return assigned

    facts = set()
    for a in sorted(selected):
        assigned = propagate(a)
        for b in selected:
            if a != b and (assigned is None or assigned[b] < 0):
                pair = tuple(sorted((a, b)))
                if pair not in original:
                    facts.add(pair)
                    if len(facts) >= MAX_FACTS:
                        return facts
    return facts


def clique_cover(selected, mutexes, check):
    # Deterministic DSATUR coloring of the complement of the mutex graph.
    neighbors = {variable: selected - {variable} for variable in selected}
    for a, b in mutexes:
        neighbors[a].discard(b)
        neighbors[b].discard(a)
    seen_colors = {variable: set() for variable in selected}
    remaining = set(selected)
    groups = defaultdict(list)
    while remaining:
        check()
        v = max(remaining, key=lambda x: (len(seen_colors[x]), len(neighbors[x]), -x))
        color = 0
        while color in seen_colors[v]:
            color += 1
        groups[color].append(v)
        remaining.remove(v)
        for other in neighbors[v] & remaining:
            seen_colors[other].add(color)
    return sorted(sorted(group) for group in groups.values())


def search(raw, check):
    n, clauses = parse(raw)
    if n > MAX_VARIABLES or len(clauses) > MAX_CLAUSES or frozenset() in clauses:
        return None
    positive = {tuple(sorted(c)) for c in clauses if 2 <= len(c) <= 64 and min(c) > 0}
    for demands, selected in demand_sets(positive, check):
        direct = {(a, b) for a, b in combinations(sorted(selected), 2) if frozenset((-a, -b)) in clauses}
        resources = clique_cover(selected, direct, check)
        if len(resources) >= len(demands):
            facts = proven_mutexes(n, clauses, selected, direct, check)
            resources = clique_cover(selected, direct | facts, check)
        if len(resources) < len(demands):
            return {
                "format": FORMAT,
                "source_sha256": sha256(raw).hexdigest(),
                "alo_groups": [list(group) for group in demands],
                "resource_cliques": resources,
            }
    return None
