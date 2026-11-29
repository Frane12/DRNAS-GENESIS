"""Research-only conflict diagnosis using original STRUCTURE and NEMESIS."""
from copy import deepcopy
from fractions import Fraction as F
from pathlib import Path
import json,sys
from structure_engine import run
from structure_nemesis import challenge
from audit_structure import verify
from physics_structure import weighted

def contradict(t):
    for c in run(t,seconds=3).get('certificates',[]):
        if c.get('status')=='AFFINE_INCONSISTENT' and verify(t,c):return c
    return None

def witness(t):
    c,reason,_=challenge(t,seconds=3)
    return c if c and verify(t,c) else None

def diagnose(rows):
    task=lambda ids:dict(mode='contradiction',rows=[rows[i] for i in ids])
    ids=list(range(len(rows))); original=task(ids); cert=contradict(original)
    if cert is None:
        model=witness(original)
        return dict(status='FEASIBLE_PREMISES' if model else 'UNKNOWN',task=original,certificate=model,scope='Supplied rational affine premises only')
    for i in ids[:]:
        candidate=[j for j in ids if j!=i]
        if candidate and contradict(task(candidate)):ids=candidate
    core=task(ids); proof=contradict(core)
    if not proof or not verify(core,proof):raise RuntimeError('Conflict replay failed')
    repairs=[]
    for i in ids:
        remaining=[j for j in ids if j!=i];sub=task(remaining)
        c=witness(sub) if remaining else None
        repairs.append(dict(removed=i,task=sub,certificate=c,status='FEASIBLE' if c else 'UNKNOWN'))
    a,b=weighted(core['rows'],proof['weights'])
    if a or F(b)>=0:raise RuntimeError('Invalid contradiction')
    bad=deepcopy(proof);bad['weights']=['0']*len(ids)
    if verify(core,bad):raise RuntimeError('Mutation accepted')
    return dict(status='PROVED_INCONSISTENT',task=original,certificate=cert,conflict_indices=ids,core_task=core,core_certificate=proof,contradiction=f'0 <= {b}',deletion_controls=repairs,minimality='VERIFIED' if all(x['status']=='FEASIBLE' for x in repairs) else 'UNKNOWN',scope='Supplied rational affine premises only; not a proof of a PDE singularity or physical impossibility without justified premises.')

def row(a,b,s='<='):return dict(a=a,b=b,sense=s)
def controls():
    cases={
      'capacity':[row({'load':-1},-16),row({'load':1},15),row({'spare':-1},0)],
      'energy':[row({'Ein':1},10),row({'Eout':-1},-12),row({'Eout':1,'Ein':-1},0)],
      'bootstrap_conflict':[row({'X':-1},'-9/8'),row({'X':1},'15/16'),row({'B':-1},0)],
      'bootstrap_open':[row({'X':1},'15/16'),row({'X':-1},0),row({'B':1},'9/8'),row({'X':1,'B':-1},0)],
      'balanced_flux':[row({'dE1':1,'F':1},0,'='),row({'dE2':1,'F':-1},0,'='),row({'dE1':1},1)],
      'no_enstrophy_bound':[row({'E':1},1,'='),row({'Z':-1},-1000)]}
    out={k:diagnose(v) for k,v in cases.items()}
    assert all(out[k]['status']=='PROVED_INCONSISTENT' and out[k]['minimality']=='VERIFIED' for k in ('capacity','energy','bootstrap_conflict'))
    assert all(out[k]['status']=='FEASIBLE_PREMISES' for k in ('bootstrap_open','balanced_flux','no_enstrophy_bound'))
    return out
if __name__=='__main__':
    if len(sys.argv)>2:raise SystemExit('Usage: insight.py [input.json]')
    result=diagnose(json.loads(Path(sys.argv[1]).read_text())['rows']) if len(sys.argv)==2 else controls()
    print(json.dumps(result,indent=2))
