#!/usr/bin/env python3
"""Generate and independently check finite energy-renewal inequalities.

No new PDE premise is inferred from a countermodel. The search uses the
existing native NS lemma engine and its NHC audit, not a second solver.
"""
import argparse,json,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[5]
sys.path.insert(0,str(ROOT/'runtime/core'))
from integration.controller import Controller
from integration.runtime import Budget,digest
from integration.ns_checkpoint import save,worker

def premise(a,sense='<=' ):return dict(a=a,sense=sense,b=0)

def generate(n,constant,selection):
    if n not in (3,5) or type(constant) is not int or not 0<=constant<=n:
        raise ValueError('Unregistered finite renewal candidate')
    if selection not in ('odd','all'):raise ValueError('Unknown objective')
    rows=[premise({'a0':-1}),premise({'b0':-1})]
    for i in range(1,n+1):
        a,b,q,d,h=(f'{x}{i}' for x in ('a','b','q','d','h'))
        rows.extend([premise({a:1,f'a{i-1}':-1,q:-1,h:1},'='),
                     premise({b:1,f'b{i-1}':-1,q:1,d:1},'='),
                     *[premise({x:-1}) for x in (a,b,d,h)]])
    coeff={f'q{i}':1 for i in range(1,n+1) if selection=='all' or i%2}
    if constant:coeff.update(a0=-constant,b0=-constant)
    return dict(kind='ns_lemma',premises=rows,conclusion=premise(coeff))

def search(out,seconds):
    budget=Budget(seconds);controller=Controller(out)
    report=dict(scope='Finite homogeneous balance implications only; countermodels are not NS trajectories.',
                continuum_R3='UNKNOWN',proof_memory_admission=False,trials=[],families=[])
    family={'id':'FT31-renewal-autolemma-v1'}
    with worker(out,family,'ns_lemmas') as checkpoint:
        if checkpoint is None:
            report['status']='ANOTHER_WORKER';return report
        for n in (3,5):
            for selection in ('all','odd'):
                lo,hi=-1,n
                observed={}
                def trial(c):
                    task=generate(n,c,selection)
                    if c in observed:return observed[c]
                    try:
                        receipt=controller.run(task,budget.child(min(15,budget.left())))
                    except TimeoutError:return 'PENDING'
                    result=receipt.get('ns_lemma',{})
                    outcome=result.get('outcome','PENDING')
                    if outcome in ('IMPLICATION_PROVED','IMPLICATION_REFUTED') and not result.get('checked_claim'):
                        raise ValueError('Missing NHC audit')
                    if receipt.get('verified_claims') or result.get('continuum_R3','UNKNOWN')!='UNKNOWN':
                        raise ValueError('Unscoped admission')
                    observed[c]=outcome
                    report['trials'].append(dict(n=n,selection=selection,C=c,outcome=outcome,
                         task_sha256=digest(task),checked_claim=result.get('checked_claim')))
                    return outcome
                # Search for sharp integer coefficient C. Both endpoints must
                # receive actual audited certificates; no monotonicity guessing.
                upper=trial(hi)
                if upper=='IMPLICATION_PROVED':
                    while hi-lo>1:
                        mid=(hi+lo)//2
                        result=trial(mid)
                        if result=='IMPLICATION_PROVED':hi=mid
                        elif result=='IMPLICATION_REFUTED':lo=mid
                        else:break
                sharp=(upper=='IMPLICATION_PROVED' and hi-lo==1 and
                       observed.get(hi)=='IMPLICATION_PROVED' and
                       (hi==0 or observed.get(hi-1)=='IMPLICATION_REFUTED'))
                report['families'].append(dict(n=n,selection=selection,
                       status='SHARP_INTEGER_BOUND' if sharp else 'PENDING',
                       coefficient=hi if upper=='IMPLICATION_PROVED' else None))
                save(checkpoint,report)
        report['status']='COMPLETE' if all(r['status']=='SHARP_INTEGER_BOUND' for r in report['families']) else 'PENDING'
        save(checkpoint,report)
    return report

def main():
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True)
    p.add_argument('--seconds',type=int,default=120);args=p.parse_args()
    if not 1<=args.seconds<=240:p.error('seconds must be 1..240')
    args.out.mkdir(parents=True,exist_ok=True)
    report=search(args.out,args.seconds)
    save(args.out/'autolemma_summary.json',report)
    print(json.dumps(report,indent=2))
if __name__=='__main__':main()
