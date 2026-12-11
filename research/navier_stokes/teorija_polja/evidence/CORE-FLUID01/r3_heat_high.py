#!/usr/bin/env python3
"""Heat-aware higher Picard orders with bounded positive polynomial majorants.

All candidates use the same Gaussian initial datum and full-space equation.
The scalar certificate remains conditional; no DNS or theorem admission.
"""
import argparse,hashlib,json
from fractions import Fraction as Q
from pathlib import Path
import r3_picard as p
import r3_horizon as old
import r3_heat as heat
from integration.runtime import Budget,digest
from integration.controller import Controller
from integration.ns_residual_contract import validate
from integration.ns_checkpoint import save,worker

BASE=Q(949,5120)
PREFIX=Q(3809,20480)
CAP=Q(8,5)
# Try higher order first, then refine the temporal partition if necessary.
METHODS=((5,32),(6,32),(5,64),(6,64))
DEGREE=12

def compress(poly,degree=DEGREE):
    """For nonnegative coefficients and 0<=theta<=1, fold all high powers."""
    if any(v<0 for v in poly):raise ValueError('Negative norm coefficient')
    if len(poly)>degree+1:
        poly=poly[:degree]+[sum(poly[degree:],Q(0))]
    result=heat.rounded(poly)
    return result

def factor(lag,m):
    # sup r^m exp(-nu lag r^2) = (m/(2e nu lag))^(m/2).
    # e>8/3; use the corresponding rational upper bound.
    if lag<=0 or type(m) is not int or m<1:raise ValueError('Invalid heat factor')
    x=Q(3*m,16)/(p.NU*lag)
    result=x**(m//2)
    if m%2:result*=p.ceil_sqrt(x)
    if result**2<x**m:raise ValueError('Heat factor rounded down')
    return result

def controls():
    original=[Q(1,7)]*20
    folded=compress(original,8)
    for x in (Q(0),Q(1,7),Q(1,2),Q(1)):
        if old.eval_poly(folded,x)<old.eval_poly(original,x):
            raise ValueError('Unsafe folding')
    if folded[8]<sum(original[8:]):raise ValueError('Lost high powers')
    if factor(Q(1,10),1)!=heat.heat_factor(Q(1,10)):
        raise ValueError('One-derivative heat factor regression')
    for m in range(1,8):
        if factor(Q(1,10),m)<factor(Q(1,5),m):
            raise ValueError('Heat factor not decreasing')
    try:compress([Q(-1)])
    except ValueError:pass
    else:raise ValueError('Accepted negative coefficient')

def family(target,order,parts,budget):
    if (order,parts) not in METHODS:raise ValueError('Unsupported higher order')
    h=target/parts
    previous=[heat.heat_bounds(i*h,order+2) for i in range(parts)]
    forcing=[[compress(p.conv_norm(a,a,j)) for j in range(-1,order+1)] for a in previous]
    stats=dict(strict_kernel_improvements=0,multiderivative_improvements=0,degree_cap=DEGREE)
    # Cache factors once for each lag and derivative count, not per history term.
    factors={(gap,m):factor(gap*h,m) for gap in range(1,parts)
             for m in range(1,order+2)}
    for n in range(1,order+1):
        budget.left()
        count=order+2-n
        areas=[[heat.area(poly,h) for poly in row] for row in forcing]
        difference=[]
        for i in range(parts):
            budget.left()
            fields=[]
            for j in range(count):
                acc=Q(0)
                for k in range(i):
                    plain=areas[k][j+1]
                    chosen=plain
                    one=plain
                    gap=i-k-1
                    if gap>0:
                        one=min(plain,factors[gap,1]*areas[k][j])
                        chosen=min([one]+[factors[gap,m]*areas[k][j+1-m]
                                          for m in range(2,j+2)])
                    if chosen<plain:stats['strict_kernel_improvements']+=1
                    if chosen<one:stats['multiderivative_improvements']+=1
                    acc+=chosen
                cur=p.scale(p.integ(forcing[i][j+1]),h)
                cur[0]+=acc
                fields.append(compress(cur))
            difference.append(fields)
        current=[[compress(p.add(previous[i][j],difference[i][j])) for j in range(count)]
                 for i in range(parts)]
        if n==order:
            residual=[compress(heat.differences(previous[i],difference[i],-1))
                      for i in range(parts)]
            return current,residual,stats
        forcing=[[compress(heat.differences(previous[i],difference[i],j))
                  for j in range(-1,count-1)] for i in range(parts)]
        previous=current
    raise ValueError('Missing reference')

def task_for(target,order,parts,budget):
    if not BASE<=target<=CAP:raise ValueError('Target out of range')
    fields,residual,stats=family(target,order,parts,budget)
    h=target/parts
    def fold(poly):
        values=p.fold_local(poly,Q(1))
        actual=list(map(Q,values))
        if any(actual[j]<poly[j] for j in range(min(8,len(poly)))):
            raise ValueError('Lost low-degree terms')
        if len(poly)>8 and actual[8]<sum(poly[8:],Q(0)):
            raise ValueError('Lost high-degree terms')
        if any(v>10**12 for v in actual):raise OverflowError('Scalar contract limit')
        return values
    segments=[dict(duration=str(h),m2=fold(p.mul(a[0],a[0])),f=fold(f),
                   g1=fold(a[1]),jump='0') for a,f in zip(fields,residual,strict=True)]
    source=dict(id=f'R3 higher heat amp={heat.AMP} order={order} parts={parts} T={target}',
        sha256=digest(dict(target=str(target),amp=str(heat.AMP),nu=str(p.NU),order=order,
            parts=parts,geometry=str(p.GEOMETRY),degree=DEGREE,
            generator=hashlib.sha256(Path(__file__).read_bytes()+Path(heat.__file__).read_bytes()
                                     +Path(p.__file__).read_bytes()).hexdigest())),
        domain='R3',norms='full_chi_euclidean')
    task=dict(kind='ns_residual',viscosity=str(p.NU),initial_error='0',segments=segments,
              source=source,max_halvings=10)
    validate(task)
    if sum(Q(s['duration']) for s in segments)!=target or any(Q(s['jump']) for s in segments):
        raise ValueError('Changed initial state or horizon')
    return task,stats

def run(out,seconds):
    controls()
    budget=Budget(seconds);controller=Controller(out)
    key=dict(id='R3-HEAT-HIGH-07',generator=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    report=dict(family=key,continuum_R3='UNKNOWN',proof_memory_admission=False,
                scope='Same Gaussian data on full R3; conditional scalar envelopes, not new DNS.',
                trials=[],status='PENDING',best_full_target=None,best_audited_prefix=None)
    with worker(out,key,'ns_residual') as checkpoint:
        if checkpoint is None:
            report['status']='ANOTHER_WORKER';return report
        def record(row):
            report['trials'].append(row)
            if 'time_covered' in row:
                prev=report['best_audited_prefix']
                if prev is None or (Q(row['time_covered']),-Q(row['error_upper']))>(Q(prev['time_covered']),-Q(prev['error_upper'])):
                    report['best_audited_prefix']=row
                if row['outcome']=='CONDITIONAL_ENVELOPE':
                    prev=report['best_full_target']
                    if prev is None or Q(row['target'])>Q(prev['target']):
                        report['best_full_target']=row
            save(checkpoint,report)
        def trial(target):
            pending=False
            for order,parts in METHODS:
                budget.left()
                row=dict(target=str(target),order=order,parts=parts,method='HIGHER_HEAT')
                try:
                    task,stats=task_for(target,order,parts,budget)
                except OverflowError as exc:
                    record(dict(row,outcome='MAJORANT_CONTRACT_LIMIT',reason=str(exc)))
                    continue
                row.update(stats);row.update(old.audited(controller,task,budget));record(row)
                if row['outcome']=='CONDITIONAL_ENVELOPE':return 'FULL'
                if 'time_covered' not in row:pending=True
            return 'PENDING' if pending else 'METHOD_LIMIT'
        try:
            task,stats=heat.task_for(BASE,4,32,budget)
            baseline=dict(target=str(BASE),order=4,parts=32,method='OLD_REPLAY',
                          **stats,**old.audited(controller,task,budget))
            record(baseline)
            if baseline['outcome']!='CONDITIONAL_ENVELOPE':
                report['status']='BASELINE_NOT_REPLAYED'
            else:
                lo=BASE
                hi=Q(1,5)
                for _ in range(4):
                    outcome=trial(hi)
                    if outcome=='FULL':
                        lo=hi
                        if lo>=CAP:
                            report['status']='BOUNDED_HORIZON_CAP_REACHED';break
                        hi=min(2*hi,CAP)
                    elif outcome=='METHOD_LIMIT':
                        for _ in range(4):
                            mid=(lo+hi)/2
                            outcome=trial(mid)
                            if outcome=='FULL':lo=mid
                            elif outcome=='METHOD_LIMIT':hi=mid
                            else:break
                        else:report['status']='METHOD_FRONTIER_LOCATED'
                        report['method_search_bracket']=[str(lo),str(hi)]
                        break
                    else:break
                else:report['status']='BOUNDED_CYCLE_COMPLETE'
        except TimeoutError:
            report['reason']='SHARED_BUDGET_EXHAUSTED'
        report['previous_best_prefix']=str(PREFIX)
        if report['best_audited_prefix']:
            report['prefix_improvement']=str(Q(report['best_audited_prefix']['time_covered'])-PREFIX)
        report['next_action']='REFINE_HIGHER_HEAT_OR_RESUME'
        save(checkpoint,report)
    return report

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--seconds',type=int,default=240)
    args=parser.parse_args()
    if not 1<=args.seconds<=240:parser.error('seconds must be 1..240')
    args.out.mkdir(parents=True,exist_ok=True)
    report=run(args.out,args.seconds)
    save(args.out/'r3_heat_high_summary.json',report)
    print(json.dumps(report,indent=2))
if __name__=='__main__':main()
