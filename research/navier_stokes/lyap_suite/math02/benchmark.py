"""Fixed-seed post-development regression, not a blinded scientific benchmark."""
import random, time, json, copy
from math02 import discover
from audit import verify
from test_math02 import task, oscillator, V, C, M, A
from fractions import Fraction as Q
rng=random.Random(29062027); rows=[]; start=time.perf_counter()
for i in range(64):
    k=Q(rng.randint(1,19),rng.randint(1,9)); c=Q(rng.randint(1,19),rng.randint(1,9)); d=Q(rng.randint(1,19),rng.randint(1,9)); family=i%4
    if family==0: t=oscillator(k,0,c); expected='INVARIANT'
    elif family==1: t=oscillator(k,d,c); expected='NONINCREASING_LYAPUNOV'
    elif family==2:
        t=task(['x','y','z'],[A(M(C(k),V('y'),V('z')),M(C(-d),V('x'))),A(M(C(c),V('x'),V('z')),M(C(-k),V('y'))),A(M(C(-k-c),V('x'),V('y')),M(C(-c),V('z')))],2); expected='STRICT_LYAPUNOV'
    else: t=task(['x','y'],[M(C(k),V('x')),M(C(-d),V('y'))],4); expected='NO_LYAPUNOV_FOUND'
    r=discover(t); certs=r['invariants']+r['lyapunov']; assert all(verify(t,v) for v in certs)
    ok=not r['lyapunov'] if family==3 else any(v['claim']==expected for v in certs)
    assert ok,(i,expected,r)
    rejected=0
    for v in certs:
        bad=copy.deepcopy(v);bad['lie']=[['1',[0]*len(t['vars'])]]
        assert not verify(t,bad);rejected+=1
    rows.append({'i':i,'expected':expected,'pass':ok,'certs':len(certs),'tampered_rejected':rejected})
res={'seed':29062027,'cases':len(rows),'passed':sum(r['pass'] for r in rows),'certificates':sum(r['certs'] for r in rows),'tampered_rejected':sum(r['tampered_rejected'] for r in rows),'elapsed_s':time.perf_counter()-start,'rows':rows}
print(json.dumps({k:v for k,v in res.items() if k!='rows'},indent=2));open('benchmark_results.json','w').write(json.dumps(res,indent=2)+'\n')
