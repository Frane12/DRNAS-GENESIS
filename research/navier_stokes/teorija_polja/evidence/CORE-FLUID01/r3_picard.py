#!/usr/bin/env python3
"""Full-space Fourier majorants for heat/Picard references (research only).

u0 = sum curl(a_i exp(-|x-c_i|^2/(2 sigma_i^2))).
Fourier convention: forward transform normalized by (2*pi)^-3.
No torus, truncation, sampled DNS premise or computed pointwise center.
All arithmetic for norm envelopes is rational and rounds upward.
"""
import argparse
from fractions import Fraction as Q
from math import comb,isqrt
import hashlib,json,sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[5]
sys.path.insert(0,str(ROOT/'runtime/core'))
from integration.runtime import Budget,digest
from integration.controller import Controller
from integration.ns_residual_contract import validate
from integration.ns_residual_audit import audit
from integration.ns_checkpoint import save,worker

NU=Q(2,25)
T=Q(1,10)
AMPLITUDES=(Q(1,100),Q(1,20),Q(1,5))
# center, vector potential axis, width: genuinely 3D, no periodic copies.
GEOMETRY=(((0,0,0),(1,0,0),Q(1)),
          ((1,0,0),(0,1,0),Q(1)),
          ((0,1,1),(0,0,1),Q(3,2)))
GRID=10**12
MAX_ORDER=4

def ceil_sqrt(x):
    v=x*GRID**2
    n=-(-v.numerator//v.denominator)
    r=isqrt(n)
    return Q(r+(r*r<n),GRID)

def add(*polys):
    return [sum((p[i] for p in polys if i<len(p)),Q(0)) for i in range(max(map(len,polys)))]

def scale(p,c):
    return [c*x for x in p]

def mul(a,b):
    out=[Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j]+=x*y
    return out

def integ(p):
    return [Q(0)]+[v/(i+1) for i,v in enumerate(p)]

def moment_even(power):
    # E|Z|^(2m) for standard 3D Gaussian: 3*5*...*(2m+1).
    if power%2 or power<0:raise ValueError('even moment required')
    v=1
    for j in range(1,power//2+1):v*=2*j+1
    return Q(v)

def moment_upper(power):
    if power%2==0:return moment_even(power)
    return ceil_sqrt(moment_even(power-1)*moment_even(power+1))

def heat_bounds(amp,count=MAX_ORDER+2):
    # |k x a| <= |k| |a|, heat multiplier <=1, triangle over centers.
    return [[sum((amp*ceil_sqrt(Q(sum(x*x for x in axis)))*moment_upper(j+1)/sigma**(j+1)
                  for _,axis,sigma in GEOMETRY),Q(0))] for j in range(count)]

def conv_norm(a,b,j):
    # chi^j of P div(a tensor b) <= sum binomial*(chi^i a)*(chi^(j+1-i) b)
    # j=-1 is the full critical residual; no positive derivative remains.
    return add(*(scale(mul(a[i],b[j+1-i]),Q(comb(j+1,i))) for i in range(j+2)))

def families(amp):
    p0=heat_bounds(amp,4)
    d1=[integ(conv_norm(p0,p0,j)) for j in range(3)]
    p1=[add(p0[j],d1[j]) for j in range(3)]
    d2=[integ(add(conv_norm(p0,d1,j),conv_norm(d1,p0,j),conv_norm(d1,d1,j))) for j in range(2)]
    p2=[add(p1[j],d2[j]) for j in range(2)]
    f0=conv_norm(p0,p0,-1)
    f1=add(conv_norm(p0,d1,-1),conv_norm(d1,p0,-1),conv_norm(d1,d1,-1))
    f2=add(conv_norm(p1,d2,-1),conv_norm(d2,p1,-1),conv_norm(d2,d2,-1))
    # independent coefficient-level identities for the first two differences.
    a,b,c,d=[x[0] for x in p0]
    A=2*a*b; B=2*a*c+2*b*b; C=2*a*d+6*b*c
    assert d1==[[0,A],[0,B],[0,C]]
    assert d2==[[0,0,a*B+b*A,2*A*B/3],
                [0,0,a*C+2*b*B+c*A,(2*A*C+2*B*B)/3]]
    assert f1==[0,2*a*A,A*A]
    assert f2==add(scale(mul(p1[0],d2[0]),Q(2)),mul(d2[0],d2[0]))
    return [(p0,f0),(p1,f1),(p2,f2)]

def higher_family(amp,order):
    """Positive full-space majorant recursion; never replace the actual PDE.
    
    d_n=p_n-p_(n-1); d_(n+1) is the heat integral of
    B(p_(n-1),d_n)+B(d_n,p_(n-1))+B(d_n,d_n).
    Each new order consumes one available derivative.
    """
    if not 1<=order<=MAX_ORDER:raise ValueError('Unsupported Picard order')
    previous=heat_bounds(amp,order+2)
    difference=[integ(conv_norm(previous,previous,j)) for j in range(order+1)]
    current=[add(previous[j],difference[j]) for j in range(order+1)]
    for n in range(1,order):
        next_difference=[integ(add(conv_norm(previous,difference,j),
                         conv_norm(difference,previous,j),
                         conv_norm(difference,difference,j)))
                         for j in range(order+1-n)]
        # Each successive difference vanishes to one higher time order.
        if any(any(poly[:n+1]) for poly in next_difference):
            raise ValueError('Incorrect Picard time order')
        previous,current,difference=current,[add(current[j],next_difference[j])
                                  for j in range(len(next_difference))],next_difference
    f=add(conv_norm(previous,difference,-1),conv_norm(difference,previous,-1),
          conv_norm(difference,difference,-1))
    # Separate direct scalar product check for the critical residual.
    if f!=add(scale(mul(previous[0],difference[0]),Q(2)),mul(difference[0],difference[0])):
        raise ValueError('Critical residual polynomial mismatch')
    if any(f[:order]):raise ValueError('Residual has wrong time order')
    return current,f

def fold_local(p,h,max_degree=8):
    # For 0<=theta<=1 and i>8, theta**i <= theta**8.
    # Preserve the first eight coefficients and add ALL high terms to degree 8.
    # No Fourier or residual truncation: this is an upward polynomial envelope.
    values=[x*h**i for i,x in enumerate(p)]
    if len(values)>max_degree+1:
        values=values[:max_degree]+[sum(values[max_degree:],Q(0))]
    if any(v<0 for v in values):raise ValueError('Nonpositive majorant')
    grid=10**30
    return [str(Q(-(-x.numerator*grid//x.denominator),grid)) for x in values]

def task_for(amp,order):
    if amp not in AMPLITUDES or type(order) is not int or not 0<=order<=MAX_ORDER:raise ValueError('Unregistered trial')
    if order<=2:
        p,f=families(amp)[order]
        if order:
            generic,other=higher_family(amp,order)
            if p[:2]!=generic[:2] or f!=other:
                raise ValueError('Recursive majorant disagrees with original formulas')
    else:
        p,f=higher_family(amp,order)
    # t=T theta; convert every polynomial coefficient, never sampled norms.
    def local(p):return fold_local(p,T)
    identity=dict(family='R3-GAUSS-PICARD-04',amp=str(amp),order=order,
                  nu=str(NU),T=str(T),geometry=str(GEOMETRY),
                  generator=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    task=dict(kind='ns_residual',viscosity=str(NU),initial_error='0',
              segments=[dict(duration=str(T),m2=local(mul(p[0],p[0])),
                             f=local(f),g1=local(p[1]),jump='0')],
              source=dict(id=f"R3 Gaussian amp={amp} Picard={order}",sha256=digest(identity),
                          domain='R3',norms='full_chi_euclidean'),max_halvings=10)
    validate(task)
    return task

def run(out,seconds):
    budget=Budget(seconds);controller=Controller(out)
    family={'id':'R3-GAUSS-PICARD-04','generator':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    summary=dict(family=family,continuum_R3='UNKNOWN',proof_memory_admission=False,
                 scope='Full-space analytic majorants for three fixed Gaussian families; scalar implication conditional on PDE/norm premises.',
                 trials=[],status='PENDING')
    with worker(out,family,'ns_residual') as checkpoint:
        if checkpoint is None:
            summary['status']='ANOTHER_WORKER';return summary
        for amp in AMPLITUDES:
            for order in range(MAX_ORDER+1):
                # Preserve the original panel; escalate only if it cannot close T.
                if order>2 and any(row['amp']==str(amp) and row['outcome']=='CONDITIONAL_ENVELOPE'
                                   for row in summary['trials']):
                    break
                try:
                    task=task_for(amp,order)
                    receipt=controller.run(task,budget.child(min(15,budget.left())))
                    result=receipt.get('ns_residual',{})
                    if result.get('outcome') not in ('CONDITIONAL_ENVELOPE','BOUND_INSUFFICIENT','STEP_LIMIT'):
                        summary['trials'].append(dict(amp=str(amp),order=order,outcome=result.get('outcome','UNKNOWN')))
                        continue
                    cert=json.loads((Path(receipt['work'])/'residual_certificate.json').read_text())
                    checked=audit(task,cert,budget)
                    for key in ('time_covered','error_upper','integrated_gradient_upper'):
                        if checked[key]!=result[key]:raise ValueError('Independent replay mismatch')
                    if receipt.get('verified_claims') or checked['continuum_R3']!='UNKNOWN':
                        raise ValueError('Unscoped admission')
                    summary['trials'].append(dict(amp=str(amp),order=order,outcome=result['outcome'],
                                                  time_covered=checked['time_covered'],error_upper=checked['error_upper'],
                                                  task_sha256=digest(task),audit=checked['audit']))
                except TimeoutError:
                    break
            # Stop the outer loop only when the shared budget is exhausted.
            try:budget.left()
            except TimeoutError:break
        summary['selection']=[]
        for amp in AMPLITUDES:
            rows=[r for r in summary['trials'] if r['amp']==str(amp) and 'time_covered' in r]
            if rows:
                best=max(rows,key=lambda r:(Q(r['time_covered']),-Q(r['error_upper']),-r['order']))
                summary['selection'].append(best)
        complete=True
        for amp in AMPLITUDES:
            rows=[r for r in summary['trials'] if r['amp']==str(amp)]
            if not all('time_covered' in r for r in rows) or not {0,1,2}<={r['order'] for r in rows}:
                complete=False
            elif not any(r['outcome']=='CONDITIONAL_ENVELOPE' for r in rows) and max(r['order'] for r in rows)<MAX_ORDER:
                complete=False
        summary['status']='PORTFOLIO_EVALUATED' if complete else 'PENDING'
        summary['next_action']='EXTEND_HORIZON_WITH_SAME_INITIAL_DATA' if complete and all(
            r['outcome']=='CONDITIONAL_ENVELOPE' for r in summary['selection']) else 'SHARPEN_MAJORANT_OR_RESUME'
        summary['max_order']=MAX_ORDER
        save(checkpoint,summary)
    return summary

def main():
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True)
    p.add_argument('--seconds',type=int,default=120);args=p.parse_args()
    if not 1<=args.seconds<=240:p.error('seconds must be 1..240')
    args.out.mkdir(parents=True,exist_ok=True)
    summary=run(args.out,args.seconds)
    save(args.out/'r3_picard_summary.json',summary)
    print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
