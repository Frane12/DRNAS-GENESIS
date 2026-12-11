#!/usr/bin/env python3
"""Bounded adaptive horizon search, with full-space Picard references.

All intervals start with the same original Gaussian data; no restart at a
numerical solution, no reset of the error, and no global regularity claim.
"""
import argparse,hashlib,json
from fractions import Fraction as Q
from math import comb
from pathlib import Path
import r3_picard as p
from integration.runtime import Budget,digest
from integration.controller import Controller
from integration.ns_residual_contract import validate
from integration.ns_residual_audit import audit
from integration.ns_checkpoint import save,worker

AMP=Q(1,5)
BASE=p.T
CAP=Q(8,5)
ORDERS=(3,4)
PARTITIONS=(4,16)
MAX_BISECTIONS=5
METHODS=tuple((n,k) for k in PARTITIONS for n in ORDERS)

def eval_poly(poly,x):
    return sum((c*x**i for i,c in enumerate(poly)),Q(0))

def translated(poly,left,h):
    """Exact coefficients of P(left+h theta), using the binomial theorem."""
    if left<0 or h<=0 or any(v<0 for v in poly):raise ValueError('Invalid positive polynomial')
    result=[sum((poly[i]*comb(i,j)*left**(i-j)*h**j
                 for i in range(j,len(poly))),Q(0)) for j in range(len(poly))]
    # Independently check rational values before the conservative degree fold.
    for theta in (Q(0),Q(1,3),Q(1)):
        if eval_poly(result,theta)!=eval_poly(poly,left+h*theta):
            raise ValueError('Polynomial translation mismatch')
    return result

def local(poly,left,h):
    full=translated(poly,left,h)
    folded=p.fold_local(full,Q(1))
    # A coefficient-by-coefficient independent check of the upper fold.
    vals=list(map(Q,folded))
    for j in range(min(8,len(full))):
        if vals[j]<full[j]:raise ValueError('Downward rounding')
    if len(full)>8 and vals[8]<sum(full[8:],Q(0)):
        raise ValueError('High-degree terms lost')
    if any(v>10**12 for v in vals):
        raise OverflowError('Full majorant exceeds bounded scalar contract')
    return folded

def make_task(horizon,order,parts):
    if not BASE<=horizon<=CAP or (order,parts) not in METHODS:
        raise ValueError('Unregistered horizon candidate')
    reference,residual=p.higher_family(AMP,order)
    m2=p.mul(reference[0],reference[0])
    h=horizon/parts
    segments=[]
    for i in range(parts):
        left=h*i
        segments.append(dict(duration=str(h),m2=local(m2,left,h),
              f=local(residual,left,h),g1=local(reference[1],left,h),jump='0'))
    identity=dict(family='R3-HORIZON-05',amp=str(AMP),nu=str(p.NU),
                  geometry=str(p.GEOMETRY),horizon=str(horizon),order=order,parts=parts,
                  generators=hashlib.sha256(Path(__file__).read_bytes()+Path(p.__file__).read_bytes()).hexdigest())
    task=dict(kind='ns_residual',viscosity=str(p.NU),initial_error='0',segments=segments,
        source=dict(id=f'R3 horizon={horizon} amp={AMP} order={order} parts={parts}',
                    sha256=digest(identity),domain='R3',norms='full_chi_euclidean'),max_halvings=10)
    validate(task)
    if sum(Q(seg['duration']) for seg in segments)!=horizon:
        raise ValueError('Incomplete time partition')
    return task

def audited(controller,task,budget):
    receipt=controller.run(task,budget.child(min(12,budget.left())))
    result=receipt.get('ns_residual',{})
    outcome=result.get('outcome','PENDING')
    row={'outcome':outcome,'task_sha256':digest(task)}
    if outcome not in ('CONDITIONAL_ENVELOPE','BOUND_INSUFFICIENT','STEP_LIMIT'):
        if receipt.get('reason')=='ERROR':raise ValueError('Native residual route failed')
        return row
    cert=json.loads((Path(receipt['work'])/'residual_certificate.json').read_text())
    checked=audit(task,cert,budget)
    for key in ('time_covered','error_upper','integrated_gradient_upper'):
        if checked[key]!=result[key]:raise ValueError('Scalar replay mismatch')
    if receipt.get('verified_claims') or checked['continuum_R3']!='UNKNOWN':
        raise ValueError('Unscoped admission')
    if outcome=='CONDITIONAL_ENVELOPE' and Q(checked['time_covered'])!=sum(Q(seg['duration']) for seg in task['segments']):
        raise ValueError('Incomplete purported full coverage')
    row.update(time_covered=checked['time_covered'],error_upper=checked['error_upper'],
               integrated_gradient_upper=checked['integrated_gradient_upper'],audit=checked['audit'])
    return row

def run(out,seconds):
    budget=Budget(seconds);controller=Controller(out)
    family={'id':'R3-HORIZON-05','amp':str(AMP),'nu':str(p.NU),
            'generator':hashlib.sha256(Path(__file__).read_bytes()+Path(p.__file__).read_bytes()).hexdigest()}
    summary=dict(family=family,continuum_R3='UNKNOWN',proof_memory_admission=False,
                 scope='One fixed full-space Gaussian family, conditional scalar comparison; no new DNS.',
                 trials=[],status='PENDING',best_full_target=None,best_audited_prefix=None)
    with worker(out,family,'ns_residual') as checkpoint:
        if checkpoint is None:
            summary['status']='ANOTHER_WORKER';return summary
        def record(row):
            summary['trials'].append(row)
            if 'time_covered' in row:
                previous=summary['best_audited_prefix']
                if previous is None or (Q(row['time_covered']),-Q(row['error_upper']))>(Q(previous['time_covered']),-Q(previous['error_upper'])):
                    summary['best_audited_prefix']=row
                if row['outcome']=='CONDITIONAL_ENVELOPE':
                    previous=summary['best_full_target']
                    if previous is None or Q(row['target'])>Q(previous['target']):
                        summary['best_full_target']=row
            save(checkpoint,summary)
        def trial(target):
            unresolved=False
            for order,parts in METHODS:
                budget.left()
                identity=dict(target=str(target),order=order,parts=parts)
                try:
                    task=make_task(target,order,parts)
                except OverflowError as exc:
                    record(dict(identity,outcome='MAJORANT_CONTRACT_LIMIT',reason=str(exc)))
                    continue
                row=dict(identity,**audited(controller,task,budget))
                record(row)
                if row['outcome']=='CONDITIONAL_ENVELOPE':
                    return 'FULL'
                if 'time_covered' not in row:
                    unresolved=True
            return 'PENDING' if unresolved else 'METHOD_LIMIT'
        try:
            # Reuse the native checkpoint and independently replay the proven baseline.
            baseline=dict(target=str(BASE),order=3,parts=1,
                          **audited(controller,p.task_for(AMP,3),budget))
            record(baseline)
            if baseline['outcome']!='CONDITIONAL_ENVELOPE':
                summary['status']='BASELINE_NOT_REPLAYED'
            else:
                lo=BASE;hi=None
                while lo<CAP:
                    target=min(2*lo,CAP)
                    outcome=trial(target)
                    if outcome=='FULL':
                        lo=target
                    elif outcome=='METHOD_LIMIT':
                        hi=target;break
                    else:
                        summary['status']='PENDING';break
                else:
                    summary['status']='BOUNDED_HORIZON_CAP_REACHED'
                if hi is not None:
                    # This is a search bracket for these methods, not a rigorous
                    # upper bound on the solution's existence or method monotonicity.
                    for _ in range(MAX_BISECTIONS):
                        target=(lo+hi)/2
                        outcome=trial(target)
                        if outcome=='FULL':lo=target
                        elif outcome=='METHOD_LIMIT':hi=target
                        else:break
                    else:
                        summary['status']='METHOD_FRONTIER_LOCATED'
                    summary['method_search_bracket']=[str(lo),str(hi)]
        except TimeoutError:
            summary['status']='PENDING'
            summary['reason']='SHARED_BUDGET_EXHAUSTED'
        summary['next_action']=('EXPAND_REGISTERED_HORIZON_CAP' if summary['status']=='BOUNDED_HORIZON_CAP_REACHED'
            else 'SHARPER_REFERENCE_OR_HEAT_SMOOTHING' if summary['status']=='METHOD_FRONTIER_LOCATED'
            else 'RESUME_AUDITED_SEARCH')
        save(checkpoint,summary)
    return summary

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--seconds',type=int,default=120)
    args=parser.parse_args()
    if not 1<=args.seconds<=240:parser.error('seconds must be 1..240')
    args.out.mkdir(parents=True,exist_ok=True)
    summary=run(args.out,args.seconds)
    save(args.out/'r3_horizon_summary.json',summary)
    print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
