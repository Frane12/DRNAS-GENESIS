"""ECC07: proof-rule closure of ECC06 toy-geometry hypotheses.
Rules are mathematically justified in RULES, not invented or proven by sampling.
No external cryptographic keys, signatures or network input.
"""
import json
from collections import Counter
from drnas_ecc06 import dataset, candidate_set, evaluate, run as ecc06_run

# Functional dependencies always compare curves over the SAME prime field,
# p > 3, with nonzero b. Each premise asserts equality of named attributes.
RULES = (
    ('R1', ('sixth_class',), 'point_count',
     'Equal sixth-power classes imply b2/b1=u^6 by cyclicity of F_p*. '
     'The bijection (x,y)->(u^2*x,u^3*y) preserves the point count, including infinity.'),
    ('R2', ('quadratic_class','cubic_class'), 'sixth_class',
     'In a cyclic group, the intersection of the squares and cubes is the sixth powers; '
     'apply this to b2/b1.'),
    ('R3', ('cubic_class',), 'is_cube',
     'The cubic class equals 1 exactly when b belongs to the subgroup of cubes.'),
    ('R4', ('cubic_class',), 'abs_trace',
     'Equal cubic classes imply b2/b1=d^3. Substitution x=d*z in the quadratic-character '
     'sum gives t2=chi(d)*t1. Thus |t2|=|t1|.'),
    ('R5', ('is_cube',), 'count_mod2',
     'Pair (x,y) with (x,-y). The remaining affine points have y=0. '
     'x^3=-b has either zero roots or gcd(3,p-1) roots, an odd number; '
     '-1 is a cube. Including infinity gives even count iff b is a cube.'),
    ('R6', ('quadratic_class',), 'count_mod3',
     'For p=1 mod 3, the order-three automorphism (x,y)->(zeta*x,y) '
     'has fixed points at infinity and at x=0, so count mod 3 is 0 for square b, '
     '1 otherwise. For p=2 mod 3, cubing is bijective and count=p+1.'),
    *tuple(('R'+str(i), ('point_count',), target,
            'At fixed p this target is a deterministic function of the point count.')
           for i,target in enumerate(('abs_trace','count_mod2','count_mod3','count_prime'),7)),
)


def derive(features, target):
    known = set(features)
    proof = []
    while True:
        if target in known:
            return proof
        changed = False
        for rid, premises, conclusion, _ in RULES:
            if set(premises) <= known and conclusion not in known:
                proof.append(rid)
                known.add(conclusion)
                changed = True
        if not changed:
            return None


def verify(features, target, proof):
    if proof is None:
        return False
    known = set(features)
    table = {r[0]:r[1:3] for r in RULES}
    for rid in proof:
        if rid not in table:
            return False
        premises, conclusion = table[rid]
        if not set(premises) <= known or conclusion in known:
            return False
        known.add(conclusion)
    return target in known


def run():
    base = ecc06_run()
    extra = dataset(67,127)
    rows = []
    for r in base['hypotheses']:
        fs,t = tuple(r['features']),r['target']
        proof = derive(fs,t)
        verified = verify(fs,t,proof)
        empirical = evaluate(fs,t,extra)
        prior = bool(r['holdout'] and r['holdout']['status']=='FINITE_ONLY')
        rows.append(dict(features=fs,target=t,prior_survivor=prior,
                         status='RULE_DERIVED' if verified else 'UNRESOLVED',
                         rule_certificate=proof,extra=empirical))
    derived = [r for r in rows if r['status']=='RULE_DERIVED']
    minimal = [r for r in derived if not any(s['target']==r['target'] and
               set(s['features']) < set(r['features']) for s in derived)]
    rules_ok = all(evaluate(fs,t,extra)['status']=='FINITE_ONLY'
                   for _,fs,t,_ in RULES)
    checks = dict(ecc06_replayed=base['status']=='PASS',
                  all_candidates_classified=len(rows)==len(list(candidate_set())),
                  no_refuted_candidate_derived=all(r['prior_survivor'] for r in derived),
                  all_survivors_derived=all(r['status']=='RULE_DERIVED' for r in rows if r['prior_survivor']),
                  no_new_counterexamples=all(r['extra']['status']=='FINITE_ONLY' for r in derived),
                  rule_lemmas_extra_consistent=rules_ok,
                  missing_premise_rejected=not verify(('quadratic_class',),'point_count',['R1']),
                  unknown_rule_rejected=not verify(('sixth_class',),'point_count',['R99']),
                  empty_proof_rejected=not verify(('sixth_class',),'point_count',[]))
    return dict(module='GENESIS-ECC07',status='PASS' if all(checks.values()) else 'FAIL',
                checks=checks,previous_candidates=len(rows),previous_survivors=sum(r['prior_survivor'] for r in rows),
                derived=len(derived),unresolved_survivors=sum(r['prior_survivor'] and r['status']=='UNRESOLVED' for r in rows),
                minimal_feature_sets=len(minimal),redundant_feature_sets=len(derived)-len(minimal),
                independent_extra_curves=len(extra),extra_fields=len({r['p'] for r in extra}),
                rules=[dict(id=i,premises=f,conclusion=t,justification=j) for i,f,t,j in RULES],
                minimal=minimal,hypotheses=rows,
                scope='Hand-justified mathematical lemmas; automatic dependency closure and certificate replay, not an independent formal proof of the lemmas. Fixed small-field validation. No cryptographic hardness inference.')


if __name__ == '__main__':
    report=run()
    print(json.dumps(report,indent=2,sort_keys=True))
    raise SystemExit(0 if report['status']=='PASS' else 1)
