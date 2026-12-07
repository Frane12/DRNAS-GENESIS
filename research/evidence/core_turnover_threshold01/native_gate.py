"""Finite rational checks of the conditional log-time gate, using native CORE.
These CNFs are finite scalar abstractions, not Navier-Stokes trajectories.
"""
import json, hashlib, subprocess, sys
from pathlib import Path
from fractions import Fraction as Q
from itertools import combinations

ROOT=Path(__file__).resolve().parents[3]
OUT=Path(sys.argv[1]).resolve()
OUT.mkdir(parents=True,exist_ok=False)
CORE=ROOT/'runtime/core'
grid=[Q(i,20) for i in range(41)]
cs=[Q(i,20) for i in range(81)]
pulse=(Q(49,16)+2*Q(9,16))/3
assert pulse==Q(67,48)

def exactly_one(xs):
    return [xs]+[[-a,-b] for a,b in combinations(xs,2)]

def check(name,ms,means,offset,expected):
    n=len(ms)+len(means)
    a=list(range(1,len(ms)+1))
    b=list(range(len(ms)+1,n+1))
    clauses=exactly_one(a)+exactly_one(b)
    witnesses=[]
    for i,m in zip(a,ms):
        for j,c in zip(b,means):
            if m*m+m>c+offset:
                clauses.append([-i,-j])
            else:
                witnesses.append((m,c))
    ref="SAT" if witnesses else "UNSAT"
    assert ref==expected,(name,ref)
    cnf=OUT/(name+'.cnf')
    cnf.write_text(f'p cnf {n} {len(clauses)}\n'+'\n'.join(' '.join(map(str,c))+' 0' for c in clauses)+'\n')
    cert=OUT/(name+'.cert')
    raw=subprocess.check_output([sys.executable,str(CORE/'run.py'),str(cnf),str(cert),'--seconds','20','--audit-seconds','20'],text=True)
    (OUT/(name+'.json')).write_text(raw)
    r=json.loads(raw)
    assert r['status']==expected,(name,r)
    assert r['returncode']==(10 if expected=='SAT' else 20)
    assert cert.is_file()
    info=dict(case=name,status=expected,variables=n,clauses=len(clauses),reference_witnesses=len(witnesses),certificate=r.get('certificate'),solve_s=r.get('solve_s'),audit_s=r.get('audit_s'),cnf_sha256=hashlib.sha256(cnf.read_bytes()).hexdigest(),certificate_sha256=hashlib.sha256(cert.read_bytes()).hexdigest())
    print(json.dumps(info),flush=True)
    return info

cases=[
 ('below_two_no_critical_mean',[m for m in grid if m>=1],[c for c in cs if c<2],Q(0),'UNSAT'),
 ('exact_two_critical',[Q(1)],[Q(2)],Q(0),'SAT'),
 ('above_two_supercritical',[m for m in grid if m>1],[Q(11,5)],Q(0),'SAT'),
 ('pulse_asymptotic_no_critical',[m for m in grid if m>=1],[pulse],Q(0),'UNSAT'),
 ('pulse_prefix_3_beta_point9',[m for m in grid if m>=Q(9,10)],[pulse],Q(1,3),'SAT'),
 ('pulse_prefix_6_beta_point9',[m for m in grid if m>=Q(9,10)],[pulse],Q(1,6),'UNSAT'),
]
results=[check(*case) for case in cases]
(OUT/'summary.json').write_text(json.dumps({'scope':'finite rational Jensen abstraction only','global_regularity':'UNKNOWN','cases':results,'core_sha256':hashlib.sha256((CORE/'bin/drnas-core').read_bytes()).hexdigest(),'checker_sha256':hashlib.sha256((CORE/'bin/check-rup').read_bytes()).hexdigest()},indent=2))
print('PASS: 6 finite native CORE queries independently checked; continuum UNKNOWN',flush=True)
