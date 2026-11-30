"""Experimental local bootstrap, exact rational arithmetic."""
from fractions import Fraction as F
from math import ceil
from . import ns61 as t61, ns60, ns_fourier as ns
VERSION='ns62-local-bootstrap-v1'
SIGNED_VERSION='ns62-signed-bootstrap-v1'
STRAIN_VERSION='ns62-strain-h1-v1'
STRAIN_CAP=F(1,16)
STRAIN_REFINEMENTS=(8,16,32,64)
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
def time_derivative(field):
    """Exact derivative of a finite exponential-polynomial Fourier field."""
    out=ns.vector_map()
    for (k,rate,h,p),v in field.items():
        ns.accumulate(out,(k,rate,h,p),v,-rate)
        if h:
            ns.accumulate(out,(k,rate,h-1,p),v,h)
    return ns.clean(out)


def signed_interval_norm(field,a,b,weighted,check=lambda:None,l2=False):
    """Rigorous midpoint Taylor enclosure, preserving signed mode sums.

    For each complex vector f_k on [a,b], use
    ||f_k(t)|| <= ||f_k(c)|| + h||f'_k(c)|| + h²/2 sup||f''_k||.
    The two point values use outward rational exponential enclosures.
    The remainder is bounded componentwise without assuming cancellations.
    No Fourier truncation. This is a research bound, not a new PDE certificate.
    """
    from collections import defaultdict
    a,b=F(a),F(b)
    if not 0<=a<=b:
        raise ValueError("invalid signed interval")
    c=(a+b)/2; h=(b-a)/2
    d1=time_derivative(field);d2=time_derivative(d1)

    def midpoint(src):
        groups=defaultdict(lambda:[[F(0)]*6,[F(0)]*6])
        for (k,r,power,phase),v in src.items():
            check()
            lo,hi=t61.expneg(r*c); factor=c**power
            left,right=groups[k]
            for i,x in enumerate(v):
                z=x*factor; j=i+3*phase
                left[j]+=z*(lo if z>=0 else hi)
                right[j]+=z*(hi if z>=0 else lo)
        return {k:ns60.sqrt_upper(sum(max(abs(x),abs(y))**2
                                    for x,y in zip(lo,hi)))
                for k,(lo,hi) in groups.items()}

    def remainder(src):
        groups=defaultdict(lambda:[F(0)]*6)
        for (k,r,power,phase),v in src.items():
            check()
            f=b**power*t61.expneg(r*a)[1]
            for i,x in enumerate(v):
                groups[k][i+3*phase]+=abs(x)*f
        return {k:ns60.sqrt_upper(sum(x*x for x in v)) for k,v in groups.items()}

    f,g,j=midpoint(field),midpoint(d1),remainder(d2)
    result=F(0)
    for k in f.keys()|g.keys()|j.keys():
        weight=ns.inverse_wave_bound(k) if weighted else F(1)
        bound=weight*(f.get(k,0)+h*g.get(k,0)+h*h*j.get(k,0)/2)
        result+=bound**2 if l2 else bound
    return t61.up(ns60.sqrt_upper(result) if l2 else result)


def signed_rows(ref,defect,w,refine,check=lambda:None):
    """Intersect the original integral majorants with local signed bounds.

    On finite intervals mass <= dt*sup ||defect|| and
    J <= dt*(sup ||reference||)^2. Both the old and new bounds are upper
    bounds, so their minimum is safe. Keep the old infinite-tail enclosure.
    Limit the more expensive signed calculation to t<=1/4.
    """
    old=rows(ref,defect,w,refine,check)
    result=[]; comparisons=[]
    for t,end,m,j in old:
        check()
        if end is not None and end<=F(1,4):
            dt=end-t
            residual=signed_interval_norm(defect,t,end,True,check)
            amplitude=signed_interval_norm(ref,t,end,False,check)
            sm=t61.up(dt*residual); sj=t61.up(dt*amplitude**2)
            nm,nj=min(m,sm),min(j,sj)
        else:
            sm,sj=None,None;nm,nj=m,j
        result.append((t,end,nm,nj))
        comparisons.append({"t":str(t),"end":str(end) if end is not None else "infinity",
                            "old_mass":str(m),"signed_mass":str(sm) if sm is not None else None,
                            "old_J":str(j),"signed_J":str(sj) if sj is not None else None,
                            "selected_mass":str(nm),"selected_J":str(nj)})
    return result,comparisons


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


def signed_search(task,w,check):
    """Opt-in signed interval method with replayable cap schedules."""
    attempts=[]
    try:
        for a,b,refine in ((F(0),F(0),4),(F(1),F(0),4),(F(1),F(0),8),(F(1),F(1),4)):
            ref=ns60.recipe(w,a,b,F(0),'none',check)
            defect=ns60.direct_defect(ref,check)
            intervals,comparison=signed_rows(ref,defect,w,refine,check)
            old=[(t,end,F(row['old_mass']),F(row['old_J']))
                 for (t,end,m,j),row in zip(intervals,comparison)]
            for delta in RESERVES:
                old_peak,old_trace=propagate(old,delta,check)
                peak,trace=propagate(intervals,delta,check)
                record={'alpha':str(a),'beta':str(b),'refine':refine,'delta':str(delta),
                        'old_completed_intervals':len(old_trace),'completed_intervals':len(trace),
                        'total_intervals':len(intervals),
                        'old_peak_ppm':old_peak,'signed_peak_ppm':peak,
                        'mass_improved_intervals':sum(F(x['selected_mass'])<F(x['old_mass']) for x in comparison),
                        'J_improved_intervals':sum(F(x['selected_J'])<F(x['old_J']) for x in comparison),
                        'first_interval':comparison[0],
                        'first_failed_start':str(intervals[len(trace)][0]) if len(trace)<len(intervals) else None}
                attempts.append(record)
                if peak is not None:
                    proof={'method':SIGNED_VERSION,'task_sha256':t61.digest(task),'alpha':str(a),
                           'beta':str(b),'refine':refine,'delta':str(delta),
                           'peak_upper_ppm':peak,'intervals':len(trace),'schedule':trace}
                    return proof,attempts
    except TimeoutError:
        attempts.append({'status':'DEADLINE'})
    except ns.WorkLimit:
        attempts.append({'status':'FOURIER_WORK_LIMIT'})
    return None,attempts


def strain_rows(ref,defect,w,refine,check=lambda:None):
    """H1 perturbation estimate with cancellation of transport.

    In normalized units, X=||grad(v)||_2 and Y=||Delta(v)||_2.
    X X' + (1-8X)Y² <= G X² + F X,
    G >= 2||sym grad U||_op,inf + ||D²U||_F,inf,
    F >= ||grad(defect)||_2.  See IRS-08 specification.
    Each finite row bounds the integrals of F and G.  The last row
    covers the entire infinite tail.  No convolution is truncated.
    """
    if type(refine) is not int or refine not in STRAIN_REFINEMENTS:
        raise ValueError("strain refinement")
    # Treat real and imaginary parts separately for the strain tensor norm.
    phases=[]
    for ph in (0,1):
        phases.append({(k,r,h,p):tuple((ns60.sqrt_upper(ns.dot(k,k))+ns.dot(k,k))*x for x in v)
                       for (k,r,h,p),v in ref.items() if p==ph})
    force={(k,r,h,p):tuple(ns60.sqrt_upper(ns.dot(k,k))*x for x in v)
           for (k,r,h,p),v in defect.items()}
    env_f=ns60.envelope(force,False,check)
    env_g={}
    for part in phases:
        for key,value in ns60.envelope(part,False,check).items():
            env_g[key]=env_g.get(key,F(0))+value
    coarse=t61.partitions(w)
    # Refine early intervals, then revert to the coarser partition. This is
    # a search budget choice only; every interval is covered.
    ts=[]
    for a,b in zip(coarse,coarse[1:]):
        n=refine if b<=F(1,4) else 1
        ts.extend(a+(b-a)*F(i,n) for i in range(n))
    ts.append(coarse[-1])
    ft=t61.tail(env_f,ts[0]);gt=t61.tail(env_g,ts[0])
    for i,a in enumerate(ts):
        check()
        b=ts[i+1] if i+1<len(ts) else None
        fn=t61.tail(env_f,b) if b is not None else (F(0),F(0))
        gn=t61.tail(env_g,b) if b is not None else (F(0),F(0))
        mass=max(F(0),ft[1]-fn[0]);growth=max(F(0),gt[1]-gn[0])
        old_mass,old_growth=mass,growth
        if b is not None and b<=F(1,4):
            dt=b-a
            mass=min(mass,t61.up(dt*signed_interval_norm(force,a,b,False,check,l2=True)))
            growth=min(growth,t61.up(dt*sum(signed_interval_norm(part,a,b,False,check)
                                           for part in phases)))
        yield (a,b,mass,growth,old_mass,old_growth)
        ft,gt=fn,gn


def strain_search(task,w,check):
    """Try scoped H1 continuation; do not promote partial interval coverage."""
    attempts=[]
    for a,b,refine in ((F(0),F(0),8),(F(1),F(0),16),(F(1),F(1),16),(F(1),F(1),32)):
        trace=[];x=F(0);failure=None
        try:
            ref=ns60.recipe(w,a,b,F(0),'none',check)
            defect=ns60.direct_defect(ref,check)
            if ns.initial(ref)!=ns.initial(w) or any(ns.dot(k,v) for (k,_,_,_),v in ref.items()):
                raise ArithmeticError("invalid reference")
            for t,end,m,g,old_m,old_g in strain_rows(ref,defect,w,refine,check):
                check()
                e=exp_upper(g)
                peak=None if e is None else t61.up((x+m)*e)
                row={'start':str(t),'end':str(end) if end is not None else 'infinity',
                     'mass':str(m),'growth':str(g),'abel_mass':str(old_m),
                     'abel_growth':str(old_g),'peak':str(peak) if peak is not None else None}
                if peak is None or peak>=STRAIN_CAP:
                    failure=dict(row,reason='H1_CAP_NOT_CLOSED');break
                x=peak
                trace.append(row)
            attempts.append({'alpha':str(a),'beta':str(b),'refine':refine,
                             'completed_intervals':len(trace),
                             'reached':trace[-1]['end'] if trace else '0',
                             'first_interval':trace[0] if trace else failure,
                             'failure':failure})
            if failure is None and trace and trace[-1]['end']=='infinity':
                return {'method':STRAIN_VERSION,'task_sha256':t61.digest(task),
                        'alpha':str(a),'beta':str(b),'refine':refine,
                        'cap':str(STRAIN_CAP),'intervals':len(trace),
                        'schedule':trace},attempts
        except TimeoutError:
            attempts.append({'alpha':str(a),'beta':str(b),'refine':refine,
                             'completed_intervals':len(trace),
                             'reached':trace[-1]['end'] if trace else '0',
                             'status':'DEADLINE'})
            break
        except ns.WorkLimit:
            attempts.append({'alpha':str(a),'beta':str(b),'refine':refine,
                             'completed_intervals':len(trace),
                             'reached':trace[-1]['end'] if trace else '0',
                             'status':'FOURIER_WORK_LIMIT'})
    return None,attempts
