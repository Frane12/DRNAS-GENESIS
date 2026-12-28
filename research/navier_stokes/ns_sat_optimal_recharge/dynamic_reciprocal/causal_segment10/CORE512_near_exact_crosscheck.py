import subprocess,json,sys,collections
from pathlib import Path
from fractions import Fraction as F
sys.set_int_max_str_digits(0)
PIN='ac1f0a731eff054ce1b40c3bdf05bfe4a19a144d'
DIR='research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment10/'
def loadpin(name):
    return json.loads(subprocess.check_output(['git','show',PIN+':'+DIR+name]))
core={}
for i in range(8):
    for row in loadpin(f'near_helical_exact_residual_{i}.json')['rows']:
        assert row['id'] not in core;core[row['id']]=row
assert len(core)==64
d=json.load(open(sys.argv[1]));ind={(x['id'],F(x['nu'])):x for x in d['rows']};assert len(ind)==320
checked=collections.Counter()
for row in ind.values():
    c=core[row['id']]
    assert c['field_sha']==row['field_sha'] and F(c['V'])==F(row['meta']['V'])>0
    checked['exact_V_replay']+=1
    for name,s in [('Qsp','PROVEN_POS'),('QKsp','PROVEN_NEG')]:
        k=name+'.centered_stretching_variance'
        assert row['all_certified_signs'][k]==s
        checked['centered_strict_sign_replay']+=1
        for z in row['original_unresolved']:
            if z['coordinate']==k:
                a,b=map(F,z['exact_interval']);l,h=map(F,c[name])
                assert max(a,l)<=min(b,h)
                checked['originally_unresolved_center_interval_overlap']+=1
    for k in ('V.Fisher_Hessian','V.density_log_gradient','V.density_square','Qsp.physical_directional'):
        if F(row['nu'])>0:
            s='PROVEN_NEG' if k in ('V.Fisher_Hessian','V.density_square') else 'PROVEN_POS'
            assert row['all_certified_signs'][k]==s
            checked['actual_five_sign_leaf_replay']+=1
mutation=loadpin('near_helical_exact_residual_mutations.json')
counts=collections.Counter();tier=collections.Counter()
for r in mutation['mutations']:
    row=ind[(r['id'],F(r['nu']))];c=core[r['id']]
    nu=F(r['nu']);delta=F(r['delta']);assert nu>0 and delta<=F(1,1000)
    M=max(abs(F(x)) for x in c[r['leaf']]);den=211*delta*delta+M
    scalar=2*den<=F(1,10**10)
    assert scalar==r['scalar_abs_pass']
    assert [2*nu**2>=t*den for t in (10**6,10**9,10**12)]==r['tiers']
    assert row['all_certified_signs'][r['leaf']+'.centered_stretching_variance'] in ('PROVEN_NEG','PROVEN_POS') and r['strict_sign_detected']
    counts[(r['leaf'],r['nu'])]+=scalar
    for n,v in zip((10**6,10**9,10**12),r['tiers']):
        tier[(r['leaf'],r['nu'],n)]+=v
assert len(mutation['mutations'])==512 and all(x==42 for x in counts.values())
out=dict(scope='Independent exact V and strict sign replay; interval intersection for original unresolved centers; five-sign scalar and tier arithmetic recomputed from separate CORE enclosure; no numerical quadrature',checked=dict(checked),near_classification=d['counts'],five_sign_scalar_stealth={str(k):v for k,v in counts.items()},five_sign_pair_threshold_if_nonzero={str(k):v for k,v in tier.items()})
print('CORE512_INDEPENDENT_EXACT_NEAR_CROSSCHECK',json.dumps(out))
Path(sys.argv[2]).write_text(json.dumps(out,indent=2))
