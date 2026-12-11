#!/usr/bin/env python3
"""Full-space heat-aware Picard bounds on the SAME initial Gaussian data.

Positive rational slab polynomials enclose all times and all frequencies.
The heat bound is for the reference/Duhamel history, not a second subtraction
of dissipation from the native error comparison. No numerical reset.
"""
import argparse,hashlib,json
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
import r3_picard as p
import r3_horizon as old
from integration.runtime import Budget,digest
from integration.controller import Controller
from integration.ns_residual_contract import validate
from integration.ns_checkpoint import save,worker

AMP=old.AMP
BASE=Q(39,320)
PREFIX=Q(5019,40960)
CAP=Q(8,5)
GRID=10**30
METHODS=((3,16),(4,16),(4,32))

def up(x):
    return Q(-(-x.numerator*GRID//x.denominator),GRID)

def rounded(poly):
    if any(x<0 for x in poly):raise ValueError('Negative norm coefficient')
    return [up(x) for x in poly]

def gaussian_moment(power):
    if power<0:raise ValueError('Invalid moment')
    if power%2==0:return p.moment_even(power)
    m=(power-1)//2
    # E|Z|^(2m+1)=2^(m+1)(m+1)! sqrt(2/pi); pi>25/8.
    return Q(2**(m+1)*factorial(m+1))*Q(4,5)

def heat_bounds(left,count):
    # For isotropic Gaussian Fourier density, radial and angular factors
    # separate. E sin(angle(k,a))=pi/4<11/14. For heat time t:
    # (1+2 nu t/sigma^2)^(-(j+4)/2) is decreasing.
    result=[]
    for j in range(count):
        total=Q(0)
        power=j+4
        for _,axis,sigma in p.GEOMETRY:
            b=1+2*p.NU*left/sigma**2
            decay=b**(-(power//2))
            if power%2:decay*=p.ceil_sqrt(1/b)
            norm=p.ceil_sqrt(Q(sum(a*a for a in axis)))
            total+=AMP*norm*Q(11,14)*gaussian_moment(j+1)*sigma**(-j-1)*decay
        result.append([up(total)])
    return result

def area(poly,h):
    return h*sum((x/Q(i+1) for i,x in enumerate(poly)),Q(0))

def heat_factor(lag):
    if lag<=0:raise ValueError('Past slab lag must be positive')
    # sup r exp(-nu lag r^2)=1/sqrt(2e nu lag);
    # e>8/3, so sqrt(3/(16 nu lag)) is an upper bound.
    f=p.ceil_sqrt(Q(3,16)/(p.NU*lag))
    if f*f<Q(3,16)/(p.NU*lag):raise ValueError('Heat factor rounded down')
    return f

def integrate_history(forcing,j,i,h,stats,use_smoothing):
    # forcing[slab][0] is chi^-1, [j+1] is chi^j.
    # Integrate every prior slab from t=0. For current slab use heat
    # contraction and integrate the entire positive local polynomial.
    accumulated=Q(0)
    for k in range(i):
        plain=area(forcing[k][j+1],h)
        chosen=plain
        if use_smoothing and k+1<i:
            smoothed=heat_factor((i-k-1)*h)*area(forcing[k][j],h)
            chosen=min(plain,smoothed)
            if chosen<plain:stats['strict_kernel_improvements']+=1
        accumulated+=chosen
    current=p.scale(p.integ(forcing[i][j+1]),h)
    current[0]+=accumulated
    return rounded(current)

def nonlinear(a,b,j):
    return p.conv_norm(a,b,j)

def differences(a,d,j):
    return p.add(nonlinear(a,d,j),nonlinear(d,a,j),nonlinear(d,d,j))

def family(horizon,order,parts,budget,use_smoothing=True):
    if (order,parts) not in METHODS:raise ValueError('Unknown heat method')
    h=horizon/parts
    stats={'strict_kernel_improvements':0}
    heat=[heat_bounds(i*h,order+2) for i in range(parts)]
    # Separate checks against the former isotropic bounds and time decay.
    original=p.heat_bounds(AMP,order+2)
    if any(heat[0][j][0]>=original[j][0] for j in range(order+2)):
        raise ValueError('Expected strict analytic angular improvement')
    if any(heat[i][j][0]>heat[i-1][j][0] for i in range(1,parts) for j in range(order+2)):
        raise ValueError('Nonmonotone heat envelope')
    previous=heat
    forcing=[[rounded(nonlinear(a,a,j)) for j in range(-1,order+1)] for a in heat]
    for n in range(1,order+1):
        budget.left()
        count=order+2-n
        difference=[]
        for i in range(parts):
            budget.left()
            difference.append([integrate_history(forcing,j,i,h,stats,use_smoothing)
                               for j in range(count)])
        current=[[rounded(p.add(previous[i][j],difference[i][j])) for j in range(count)]
                 for i in range(parts)]
        if n==order:
            residual=[rounded(differences(previous[i],difference[i],-1)) for i in range(parts)]
            return current,residual,stats
        forcing=[[rounded(differences(previous[i],difference[i],j))
                  for j in range(-1,count-1)] for i in range(parts)]
        previous=current
    raise ValueError('Missing reference')

def task_for(target,order,parts,budget,use_smoothing=True):
    fields,residual,stats=family(target,order,parts,budget,use_smoothing)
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
    source=dict(id=f'R3 heat-aware amp={AMP} order={order} parts={parts} T={target}',
        sha256=digest(dict(target=str(target),amp=str(AMP),nu=str(p.NU),order=order,
            parts=parts,smoothing=use_smoothing,geometry=str(p.GEOMETRY),
            generator=hashlib.sha256(Path(__file__).read_bytes()+Path(p.__file__).read_bytes()).hexdigest())),
        domain='R3',norms='full_chi_euclidean')
    task=dict(kind='ns_residual',viscosity=str(p.NU),initial_error='0',segments=segments,
              source=source,max_halvings=10)
    validate(task)
    if sum(Q(s['duration']) for s in segments)!=target or any(Q(s['jump']) for s in segments):
        raise ValueError('Changed initial state or horizon')
    return task,stats

def run(out,seconds):
    budget=Budget(seconds);controller=Controller(out)
    key=dict(id='R3-HEAT-06',generator=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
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
                row=dict(target=str(target),order=order,parts=parts,method='HEAT_AWARE')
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
            # Replay the former best complete horizon, not a writable summary.
            baseline=dict(target=str(BASE),order=4,parts=16,method='OLD_REPLAY',
                          **old.audited(controller,old.make_task(BASE,4,16),budget))
            record(baseline)
            if baseline['outcome']!='CONDITIONAL_ENVELOPE':
                report['status']='BASELINE_NOT_REPLAYED'
            else:
                lo=BASE
                # First address the previous failed target directly.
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
        report['next_action']='REFINE_HEAT_MAJORANT_OR_RESUME'
        save(checkpoint,report)
    return report

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--seconds',type=int,default=150)
    args=parser.parse_args()
    if not 1<=args.seconds<=240:parser.error('seconds must be 1..240')
    args.out.mkdir(parents=True,exist_ok=True)
    report=run(args.out,args.seconds)
    save(args.out/'r3_heat_summary.json',report)
    print(json.dumps(report,indent=2))
if __name__=='__main__':main()
