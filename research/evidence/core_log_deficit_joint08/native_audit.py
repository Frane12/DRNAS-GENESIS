"""Exact finite joint-gap and log-clock tests, independently audited by CORE.
Not a continuum NS proof or a six-vortex simulation."""
import hashlib
import itertools
import json
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path

ROOT=Path(__file__).resolve().parents[3]
CORE=ROOT/'runtime/core'
OUT=Path(sys.argv[1]).resolve()
OUT.mkdir(parents=True,exist_ok=False)
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def onehot(ids):
    return [ids]+[[-i,-j] for i,j in itertools.combinations(ids,2)]

def check(name,domains,predicate,expected):
    groups=[]; n=0
    for ds in domains:
        groups.append(list(range(n+1,n+1+len(ds))))
        n+=len(ds)
    clauses=[c for g in groups for c in onehot(g)]
    count=0; witness=None
    for indices in itertools.product(*(range(len(ds)) for ds in domains)):
        vals=tuple(ds[i] for ds,i in zip(domains,indices))
        allowed=bool(predicate(*vals))
        if allowed:
            count+=1
            if witness is None:witness=[str(v) for v in vals]
        else:
            clauses.append([-g[i] for g,i in zip(groups,indices)])
    assert ('SAT' if count else 'UNSAT')==expected,(name,count)
    src=OUT/(name+'.cnf')
    src.write_text(f'p cnf {n} {len(clauses)}\n'+''.join(' '.join(map(str,c))+' 0\n' for c in clauses))
    cert=OUT/(name+'.cert')
    raw=subprocess.check_output([sys.executable,str(CORE/'run.py'),str(src),str(cert),'--seconds','20','--audit-seconds','20'],text=True)
    (OUT/(name+'.json')).write_text(raw)
    r=json.loads(raw)
    assert r['status']==expected and r['returncode']==(10 if expected=='SAT' else 20),(name,r)
    assert r.get('certificate')==('MODEL' if expected=='SAT' else 'DRUP'),(name,r)
    assert cert.is_file()
    info={'case':name,'status':expected,'allowed_assignments':count,'witness':witness,'clauses':len(clauses),'certificate':r['certificate'],'cnf_sha256':sha(src),'certificate_sha256':sha(cert),'solve_s':r.get('solve_s'),'audit_s':r.get('audit_s')}
    print(json.dumps(info),flush=True)
    return info

V=list(map(Q,['0','1/4','1/2','1']))
G=[V]*4
# a,b are L-sigma at two active vorticity maxima; d,e are diffusion deficits.
def joint(a,b,d,e):return min(a+d,b+e)
def separate(a,b,d,e):return min(a,b)+min(d,e)
M=list(map(Q,['0','1/2','1','5/4','3/2','2']))
J=V
C=list(map(Q,['1','2','3','15/4','4','6']))
O=V
def clock(m,j,c,o):
    return m*m+m<=c+o
D=[M,J,C,O]
queries=[
 ('joint_below_separate',G,lambda a,b,d,e:joint(a,b,d,e)<separate(a,b,d,e),'UNSAT'),
 ('strict_joint_improvement',G,lambda a,b,d,e:joint(a,b,d,e)>separate(a,b,d,e),'SAT'),
 ('zero_separate_positive_joint',G,lambda a,b,d,e:separate(a,b,d,e)==0 and joint(a,b,d,e)>0,'SAT'),
 ('zero_active_gap_positive_joint',G,lambda a,b,d,e:min(a+d,b+e)==0 and joint(a,b,d,e)>0,'UNSAT'),
 ('critical_effective_at_c2_positive_gap',D,lambda m,j,c,o:c==2 and o==0 and j>0 and m-j>=1 and clock(m,j,c,o),'UNSAT'),
 ('critical_effective_at_c3_gap_half',D,lambda m,j,c,o:c==3 and o==0 and j>=Q(1,2) and m-j>=1 and clock(m,j,c,o),'UNSAT'),
 ('critical_effective_at_shifted_boundary',D,lambda m,j,c,o:c==Q(15,4) and o==0 and j==Q(1,2) and m-j==1 and clock(m,j,c,o),'SAT'),
 ('critical_effective_without_gap',D,lambda m,j,c,o:c==2 and o==0 and j==0 and m==1 and clock(m,j,c,o),'SAT'),
 ('finite_prefix_can_allow_critical',D,lambda m,j,c,o:c==3 and o==1 and j==Q(1,2) and m-j>=1 and clock(m,j,c,o),'SAT'),
 ('joint_jensen_margin_violation',D,lambda m,j,c,o:clock(m,j,c,o) and m-j>=1 and c+o<(1+j)**2+(1+j),'UNSAT')
]
results=[check(*case) for case in queries]
(OUT/'summary.json').write_text(json.dumps({'scope':'finite arithmetic abstraction; no PDE realizability or continuum proof','global_regularity':'UNKNOWN','cases':results,'core_sha256':sha(CORE/'bin/drnas-core'),'checker_sha256':sha(CORE/'bin/check-rup')},indent=2))
print('NATIVE_JOINT_DEFICIT_VERIFIED',len(results),'SAT',sum(r['status']=='SAT' for r in results),'UNSAT',sum(r['status']=='UNSAT' for r in results),flush=True)
