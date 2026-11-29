"""Experimental local bootstrap, exact rational arithmetic."""
from fractions import Fraction as F
from math import ceil
from . import ns61 as t61, ns60, ns_fourier as ns
VERSION='ns62-local-bootstrap-v1'
PPM=10**6
RESERVES=(F(1,16), F(1,64))
REFINEMENTS=(1,2,4,8)
CAPS=tuple(F(i,64) for i in range(1,60))
def rows(ref,defect,w,refine,check=lambda:None):
    if type(refine) is not int or refine not in REFINEMENTS: raise ValueError('refinement')
    f=ns60.envelope(defect,True,check); a2=t61.square(ns60.envelope(ref,False,check),check)
    coarse=t61.partitions(w)
    ts=[a+(b-a)*F(i,refine) for a,b in zip(coarse,coarse[1:]) for i in range(refine)]+[coarse[-1]]
    ft=[]; jt=[]
    for t in ts:
        check()
        ft.append(t61.tail(f,t))
        jt.append(t61.tail(a2,t))
    ft.append((F(0),F(0))); jt.append((F(0),F(0)))
    return [(t,ts[i+1] if i+1<len(ts) else None,max(F(0),ft[i][1]-ft[i+1][0]),max(F(0),jt[i][1]-jt[i+1][0])) for i,t in enumerate(ts)]
def exp_upper(x):
    n=0
    while x>1:
        x/=2;n+=1
        if n>16: return None
    term=total=F(1)
    for i in range(1,25):
        term*=x/i; total+=term
    total=t61.up(total+term*x/25/(1-x/26))
    for _ in range(n):
        total=t61.up(total*total)
        if total>10**30:return None
    return total
def propagate(intervals,delta,check=lambda:None):
    if delta not in RESERVES: raise ValueError('reserve')
    x=F(0); trace=[]
    for t,end,mass,j in intervals:
        check()
        lower=x+mass; found=None
        for q in CAPS:
            if q<=lower or q+delta>=1:continue
            e=exp_upper(t61.up(j/(1-q-delta)))
            if e is None:continue
            peak=t61.up(lower*e)
            if peak<q:
                decay=t61.expneg(delta*(end-t))[1] if end is not None else F(1)
                endpoint=t61.up((x*decay+mass)*e)
                found=(q,peak,endpoint);break
        if found is None:return None,trace
        q,peak,x=found
        trace.append({'start':str(t),'end':str(end) if end is not None else 'infinity','cap':str(q),'peak_ppm':ceil(peak*PPM),'endpoint_ppm':ceil(x*PPM)})
    return max((r['peak_ppm'] for r in trace),default=0),trace


def search(task,w,check):
    """Try the standard second-order recipe, then the bounded alternatives."""
    attempts=[]
    recipes=((F(1),F(1)),(F(0),F(0)),*ns60.SECOND)
    for a,b in dict.fromkeys(recipes):
        ref=ns60.recipe(w,a,b,F(0),'none',check)
        defect=ns60.direct_defect(ref,check)
        refinements=REFINEMENTS if a==b==1 else (REFINEMENTS[-1],)
        for refine in refinements:
            intervals=rows(ref,defect,w,refine,check)
            for delta in RESERVES:
                peak,trace=propagate(intervals,delta,check)
                attempts.append({'alpha':str(a),'beta':str(b),'refine':refine,
                                 'delta':str(delta),'completed_intervals':len(trace)})
                if peak is not None:
                    proof={'method':VERSION,'task_sha256':t61.digest(task),'alpha':str(a),'beta':str(b),
                           'refine':refine,'delta':str(delta),'peak_upper_ppm':peak,
                           'intervals':len(trace),'schedule':trace}
                    return proof,attempts
    return None,attempts
