"""Experimental local bootstrap, exact rational arithmetic."""
from fractions import Fraction as F
from math import ceil
from . import ns61 as t61, ns60, ns_fourier as ns
VERSION='ns62-local-bootstrap-v1'
SIGNED_VERSION='ns62-signed-bootstrap-v1'
STRAIN_VERSION='ns62-strain-h1-v1'
ADAPTIVE_VERSION='ns62-adaptive-h1-v1'
RENEWAL_VERSION='ns62-renewal-h1-v1'
MATRIX_VERSION='ns62-matrix-h1-v1'
ENERGY_MATRIX_VERSION='ns62-signed-energy-matrix-v1'
TRIAD_VERSION='ns62-vorticity-triad-v1'
CONTINUOUS_VERSION='ns62-continuous-barrier-v1'
RATIONAL_VERSION='ns62-rational-barrier-v1'
OPTIMIZED_VERSION='ns62-global-residual-v1'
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


# IRS-09. Frequency splitting and cap selection use exact rational arithmetic.
# Existing strain_bootstrap and its replay contract remain unchanged.
from functools import lru_cache
ADAPTIVE_SPLITS=(0,1,2,4,8,16)
ADAPTIVE_CAPS=tuple(map(F,('1/16','3/32','1/8','3/16','1/4','3/8','1/2','3/4','1','3/2','2','3','4')))

@lru_cache(None)
def adaptive_constants(M):
    """A_M²=sum_{0<|k|_inf<=M}|k|^-2, B_M² bounds the complementary sum |k|^-4."""
    if type(M) is not int or M not in ADAPTIVE_SPLITS:
        raise ValueError("frequency split")
    from collections import Counter
    N=M or 8
    counts=Counter(i*i+j*j+k*k for i in range(-N,N+1)
                   for j in range(-N,N+1) for k in range(-N,N+1) if i or j or k)
    # Round each positive shell contribution upward to avoid large denominators.
    def upper(power):
        return sum((F(ceil(F(n*10**8,s**power)),10**8) for s,n in counts.items()),F(0))
    tail=F(24,N)+F(2,3*N**3)
    return (F(0),ns60.sqrt_upper(upper(2)+tail)) if M==0 else (upper(1),ns60.sqrt_upper(tail))

@lru_cache(None)
def adaptive_parameters(q,M):
    """Return positive dissipation reserve d and extra linear growth c*q²."""
    A2,B=adaptive_constants(M)
    slack=1-B*q
    if slack<=0:return None
    if M==0:return slack,F(0)
    d=slack/2
    return d,A2*q*q/(4*d)

def adaptive_step(x,t,end,m,g,q,M):
    if q not in ADAPTIVE_CAPS or type(M) is not int or M not in ADAPTIVE_SPLITS:
        return None
    params=adaptive_parameters(q,M)
    if params is None:return None
    d,extra=params
    if end is None:
        if extra:return None
        dt=None
        growth=g
    else:
        dt=end-t
        if dt<=0:return None
        growth=t61.up(g+extra*dt)
    e=exp_upper(growth)
    if e is None:return None
    peak=t61.up((x+m)*e)
    if not peak<q:return None
    endpoint=peak if dt is None else t61.up((x*t61.expneg(d*dt)[1]+m)*e)
    return {'start':str(t),'end':str(end) if end is not None else 'infinity',
            'mass':str(m),'growth':str(g),'cap':str(q),'split':M,
            'reserve':str(d),'extra_rate':str(extra),'peak':str(peak),
            'endpoint':str(endpoint)}

def adaptive_search(task,w,check):
    attempts=[]
    for a,b,refine in ((F(0),F(0),8),(F(1),F(0),16),(F(1),F(1),16),(F(1),F(1),32)):
        trace=[];x=F(0);failure=None
        try:
            ref=ns60.recipe(w,a,b,F(0),'none',check)
            defect=ns60.direct_defect(ref,check)
            if ns.initial(ref)!=ns.initial(w) or any(ns.dot(k,v) for (k,_,_,_),v in ref.items()):
                raise ArithmeticError("invalid reference")
            for t,end,m,g,old_m,old_g in strain_rows(ref,defect,w,refine,check):
                check();best=None;score=None
                for q in ADAPTIVE_CAPS:
                    if q<=x+m:continue
                    for M in ADAPTIVE_SPLITS:
                        check()
                        row=adaptive_step(x,t,end,m,g,q,M)
                        if row is None:continue
                        s=(F(row['endpoint']),F(row['peak']),q,M)
                        if score is None or s<score:best,score=row,s
                if best is None:
                    failure={'start':str(t),'end':str(end) if end is not None else 'infinity',
                             'initial_bound':str(x),'mass':str(m),'growth':str(g),
                             'reason':'NO_ADAPTIVE_CAP_CLOSED'}
                    break
                trace.append(best);x=F(best['endpoint'])
            attempts.append({'alpha':str(a),'beta':str(b),'refine':refine,
                             'completed_intervals':len(trace),
                             'reached':trace[-1]['end'] if trace else '0',
                             'max_cap':str(max((F(r['cap']) for r in trace),default=F(0))),
                             'max_peak':str(max((F(r['peak']) for r in trace),default=F(0))),
                             'split_counts':{str(M):sum(r['split']==M for r in trace) for M in ADAPTIVE_SPLITS},
                             'last_interval':trace[-1] if trace else None,'failure':failure})
            if failure is None and trace and trace[-1]['end']=='infinity':
                return {'method':ADAPTIVE_VERSION,'task_sha256':t61.digest(task),
                        'alpha':str(a),'beta':str(b),'refine':refine,
                        'intervals':len(trace),'schedule':trace},attempts
        except TimeoutError:
            attempts.append({'alpha':str(a),'beta':str(b),'refine':refine,
                             'completed_intervals':len(trace),'reached':trace[-1]['end'] if trace else '0',
                             'status':'DEADLINE'})
            break
        except ns.WorkLimit:
            attempts.append({'alpha':str(a),'beta':str(b),'refine':refine,
                             'completed_intervals':len(trace),'reached':trace[-1]['end'] if trace else '0',
                             'status':'FOURIER_WORK_LIMIT'})
    return None,attempts


# IRS-10: piecewise polynomial reference renewal. Projection is allowed
# ONLY in the reference generator; residuals and interface jumps are full.
RENEWAL_POLICIES=((3,24,F(1,128)),(4,32,F(1,128)),(3,32,F(1,64)))
RENEWAL_MAX_STAGES=64
RENEWAL_GRID=10**12

def renewal_round(state,limit,check=lambda:None):
    """Select bounded reference support and rational solenoidal coefficients.

    State keys are (wavevector, phase). Conjugate pairs are kept together.
    Any difference from an incoming endpoint is charged as an H1 jump.
    """
    from math import floor
    if type(limit) is not int or not 1<=limit<=32:
        raise ValueError("renewal mode limit")
    out={}
    for p in (0,1):
        keys=[k for k,ph in state if ph==p and k>ns.ZERO]
        keys.sort(key=lambda k:(-ns.dot(k,k)*ns.dot(state[k,p],state[k,p]),k))
        for k in keys[:limit]:
            check()
            a=state[k,p];pivot=max(range(3),key=lambda j:abs(k[j]))
            v=[F(floor(x*RENEWAL_GRID+F(1,2)),RENEWAL_GRID) for x in a]
            v[pivot]=-sum(k[j]*v[j] for j in range(3) if j!=pivot)/k[pivot]
            if any(v):
                out[k,p]=tuple(v)
                out[tuple(-j for j in k),p]=tuple((-1)**p*x for x in v)
    return out

def renewal_lift(state):
    return {(k,0,0,p):v for (k,p),v in state.items()}

def renewal_h1(state):
    return ns60.sqrt_upper(sum((ns.dot(k,k)*ns.dot(v,v)
                                for (k,p),v in state.items()),F(0)))

def renewal_recipe(state,degree,limit,check=lambda:None):
    """Local polynomial in elapsed time s. Preserve the exact starting state."""
    if degree not in (3,4,6):
        raise ValueError("renewal degree")
    if any(k==ns.ZERO or ns.dot(k,v) or
           state.get((tuple(-j for j in k),p))!=tuple((-1)**p*x for x in v)
           for (k,p),v in state.items()):
        raise ValueError("invalid renewal state")
    cs=[state];lifts=[renewal_lift(state)]
    for n in range(degree):
        check()
        heat={key:tuple(-ns.dot(key[0],key[0])*x for x in v)
              for key,v in cs[-1].items()}
        nonlinear=ns.combine(*[(1,ns.initial(ns60.nonlinear(lifts[j],lifts[n-j],check)))
                              for j in range(n+1)])
        next_state=ns.combine((F(1,n+1),heat),(F(1,n+1),nonlinear))
        cs.append(renewal_round(next_state,limit,check))
        lifts.append(renewal_lift(cs[-1]))
    ref={(k,0,h,p):v for h,c in enumerate(cs) for (k,p),v in c.items()}
    if ns.initial(ref)!=state:
        raise ArithmeticError("renewal initial mismatch")
    # Includes every generated Fourier mode, even outside the retained support.
    defect=ns60.direct_defect(ref,check)
    return ref,defect

def renewal_integrals(ref,defect,dt,check=lambda:None):
    """Integrate a positive polynomial envelope on a finite local interval.

    For each temporal power, use Parseval aggregation for grad R, then
    triangle across powers. For G use the IRS-08 real-phase mode bound.
    """
    from collections import defaultdict
    f2=defaultdict(F);g=defaultdict(F)
    if dt<=0:raise ValueError("nonpositive renewal step")
    for (k,r,h,p),v in defect.items():
        check()
        if r:raise ValueError("expected polynomial defect")
        f2[h]+=ns.dot(k,k)*ns.dot(v,v)
    for (k,r,h,p),v in ref.items():
        check()
        if r:raise ValueError("expected polynomial reference")
        m=ns.dot(k,k)
        g[h]+=(ns60.sqrt_upper(m)+m)*ns60.sqrt_upper(ns.dot(v,v))
    mass=sum((ns60.sqrt_upper(v)*dt**(h+1)/(h+1) for h,v in f2.items()),F(0))
    growth=sum((v*dt**(h+1)/(h+1) for h,v in g.items()),F(0))
    return t61.up(mass),t61.up(growth)

def renewal_endpoint(ref,dt,limit,check=lambda:None):
    exact=ns.vector_map()
    for (k,r,h,p),v in ref.items():
        check()
        if r:raise ValueError("expected polynomial endpoint")
        ns.accumulate(exact,(k,p),v,dt**h)
    exact=ns.clean(exact)
    nxt=renewal_round(exact,limit,check)
    jump=renewal_h1(ns.combine((1,exact),(-1,nxt)))
    return nxt,jump

def renewal_tail(state,check=lambda:None):
    """Heat reference from the current endpoint, with its entire nonlinear defect."""
    ref={(k,ns.dot(k,k),0,p):v for (k,p),v in state.items()}
    defect=ns60.direct_defect(ref,check)
    mass=F(0);growth=F(0)
    # All rates are strictly positive. Termwise integrated triangle bounds.
    for (k,r,h,p),v in defect.items():
        check()
        mass+=ns60.sqrt_upper(ns.dot(k,k)*ns.dot(v,v))*ns.moment(r,h)
    for (k,r,h,p),v in ref.items():
        check()
        m=ns.dot(k,k)
        growth+=(ns60.sqrt_upper(m)+m)*ns60.sqrt_upper(ns.dot(v,v))*ns.moment(r,h)
    return t61.up(mass),t61.up(growth)

def renewal_choose(x,t,end,m,g,check=lambda:None):
    best=None;score=None
    for q in ADAPTIVE_CAPS:
        if q<=x+m:continue
        for M in ((0,) if end is None else ADAPTIVE_SPLITS):
            check()
            row=adaptive_step(x,t,end,m,g,q,M)
            if row is None:continue
            s=(F(row['endpoint']),F(row['peak']),q,M)
            if score is None or s<score:best,score=row,s
    return best

def renewal_search(task,w,check):
    """Bounded stagewise continuation, carrying every certified interface error."""
    attempts=[]
    for degree,limit,max_step in RENEWAL_POLICIES:
        trace=[];t=F(0);x=F(0);state=ns.initial(w);failure=None
        try:
            for stage in range(RENEWAL_MAX_STAGES+1):
                check()
                # At least two finite stages exercise the renewal interface.
                # The H1 threshold here gates an optional search, not a proof.
                if stage>=2 and renewal_h1(state)<4:
                    m,g=renewal_tail(state,check)
                    row=renewal_choose(x,t,None,m,g,check)
                    if row is not None:
                        row.update(kind='heat_tail',initial_bound=str(x))
                        trace.append(row)
                        attempts.append({'degree':degree,'mode_limit':limit,
                                         'max_step':str(max_step),'completed_stages':stage,
                                         'reached':'infinity','last_interval':row})
                        return {'method':RENEWAL_VERSION,'task_sha256':t61.digest(task),
                                'degree':degree,'mode_limit':limit,'max_step':str(max_step),
                                'intervals':len(trace),'schedule':trace},attempts
                if stage==RENEWAL_MAX_STAGES:
                    failure={'reason':'STAGE_LIMIT','start':str(t)};break
                ref,defect=renewal_recipe(state,degree,limit,check)
                best=None
                for j in range(6):
                    dt=max_step/2**j;end=t+dt
                    m,g=renewal_integrals(ref,defect,dt,check)
                    row=renewal_choose(x,t,end,m,g,check)
                    if row is None:continue
                    nxt,jump=renewal_endpoint(ref,dt,limit,check)
                    carried=t61.up(F(row['endpoint'])+jump)
                    # Prevent interface losses from consuming the entire
                    # admissible range of the next stage.
                    if carried>=max(ADAPTIVE_CAPS):continue
                    row.update(kind='renewal',initial_bound=str(x),jump=str(jump),
                               next_bound=str(carried),reference_terms=len(ref),
                               residual_terms=len(defect),next_modes=len(nxt))
                    best=(row,nxt,carried,end)
                    break
                if best is None:
                    failure={'reason':'NO_RENEWAL_STEP_CLOSED','start':str(t),
                             'initial_bound':str(x),'mass_at_smallest_step':str(m),
                             'growth_at_smallest_step':str(g)}
                    break
                row,state,x,t=best;trace.append(row)
            attempts.append({'degree':degree,'mode_limit':limit,'max_step':str(max_step),
                             'completed_stages':len(trace),'reached':str(t),
                             'carried_bound':str(x),
                             'total_interface_jumps':str(sum((F(r['jump']) for r in trace),F(0))),
                             'last_interval':trace[-1] if trace else None,'failure':failure})
        except TimeoutError:
            attempts.append({'degree':degree,'mode_limit':limit,'max_step':str(max_step),
                             'completed_stages':len(trace),'reached':str(t),
                             'carried_bound':str(x),'last_interval':trace[-1] if trace else None,
                             'status':'DEADLINE'})
            break
        except ns.WorkLimit:
            attempts.append({'degree':degree,'mode_limit':limit,'max_step':str(max_step),
                             'completed_stages':len(trace),'reached':str(t),
                             'carried_bound':str(x),'last_interval':trace[-1] if trace else None,
                             'status':'FOURIER_WORK_LIMIT'})
    return None,attempts


# IRS-11: a cooperative two-band H1 comparison, not a finite PDE truncation.
MATRIX_POLICIES=((4,32,F(1,128),1),(4,32,F(1,128),2),(3,24,F(1,128),1))
MATRIX_CAPS=tuple(map(F,('1/64','1/32','1/16','3/32','1/8','3/16','1/4','3/8','1/2','3/4','1','3/2','2','3','4')))

def band(k,M):
    return int(max(map(abs,k))>M)

@lru_cache(None)
def matrix_low_modes(M):
    if type(M) is not int or M not in (1,2):
        raise ValueError("matrix split")
    return tuple((i,j,k) for i in range(-M,M+1)
                 for j in range(-M,M+1) for k in range(-M,M+1) if i or j or k)

@lru_cache(None)
def matrix_constants(M):
    from collections import Counter
    low=matrix_low_modes(M);lam=(M+1)**2; N=8
    counts=Counter(i*i+j*j+k*k for i in range(-N,N+1)
                   for j in range(-N,N+1) for k in range(-N,N+1)
                   if max(abs(i),abs(j),abs(k))>M)
    tail=sum((F(ceil(F(n*10**8,s*s)),10**8) for s,n in counts.items()),F(0))
    B=ns60.sqrt_upper(tail+F(24,N)+F(2,3*N**3))
    A=ns60.sqrt_upper(adaptive_constants(M)[0])
    C=ns60.sqrt_upper(sum(ns.dot(k,k)**2 for k in low))
    D=ns60.sqrt_upper(2*len(low))*(1+F(2*M,M+1))
    return B,C,4*M*A,D,lam

@lru_cache(maxsize=8192)
def matrix_shift(r,M):
    """Operator upper bounds for one Fourier shift across the two bands.

    For p -> k=p+r, the weighted H1 linearized block is bounded by
    |U_r| min(2|k|²/|p|, |k|(1+|r|/|p|)).
    One side is finite; enumerate every possible crossing. Leray projection
    has norm <=1. The sum of shifts bounds the entire off-diagonal operator.
    """
    low=matrix_low_modes(M); r2=ns.dot(r,r); bounds=[F(0),F(0)]
    for v in low:
        for direction in (0,1):
            if direction==0:
                k=v;p=tuple(a-b for a,b in zip(k,r))
                if not band(p,M):continue
            else:
                p=v;k=tuple(a+b for a,b in zip(p,r))
                if not band(k,M):continue
            p2=ns.dot(p,p);k2=ns.dot(k,k)
            if not p2 or not k2:continue
            c=min(2*k2*ns60.sqrt_upper(F(1,p2)),
                  ns60.sqrt_upper(k2)*(1+ns60.sqrt_upper(F(r2,p2))))
            bounds[direction]=max(bounds[direction],c)
    return tuple(bounds)

def matrix_coefficients(ref,defect,M,check=lambda:None):
    """Power-by-power nonnegative coefficient bounds; no convolution cutoff."""
    from collections import defaultdict
    growth=defaultdict(lambda:[F(0)]*4)
    force=defaultdict(lambda:[F(0)]*2)
    for (r,rate,h,phase),a in ref.items():
        check()
        if rate!=0:raise ValueError("matrix requires local polynomial")
        s=ns.dot(r,r);norm=ns60.sqrt_upper(ns.dot(a,a))
        root=ns60.sqrt_upper(s);cross=matrix_shift(r,M)
        row=growth[h]
        row[0]+=(root+s)*norm
        row[1]+=cross[0]*norm
        row[2]+=cross[1]*norm
        row[3]+=(root+F(s,M+1))*norm
    for (k,rate,h,phase),a in defect.items():
        check()
        if rate!=0:raise ValueError("matrix requires local polynomial defect")
        force[h][band(k,M)]+=ns.dot(k,k)*ns.dot(a,a)
    return dict(growth),{h:[ns60.sqrt_upper(a) for a in v] for h,v in force.items()}

def matrix_interval(coeff,dt):
    if dt<=0:raise ValueError("nonpositive interval")
    growth,force=coeff
    rates=[t61.up(sum((row[i]*dt**h for h,row in growth.items()),F(0)))
           for i in range(4)]
    mass=[t61.up(sum((row[i]*dt**(h+1)/(h+1) for h,row in force.items()),F(0)))
          for i in range(2)]
    return rates,mass

def matrix_mul(A,B):
    return [[t61.up(sum((A[i][k]*B[k][j] for k in range(2)),F(0)))
             for j in range(2)] for i in range(2)]

def matrix_vec(A,v):
    return [t61.up(sum((a*b for a,b in zip(row,v)),F(0))) for row in A]

def matrix_exp_positive(A,dt):
    """Entrywise rational upper enclosure of exp(dt A) for A >= 0."""
    from math import factorial
    if dt<=0 or any(a<0 for row in A for a in row):
        raise ValueError("nonnegative matrix required")
    Z=[[a*dt for a in row] for row in A]
    L=max(map(sum,Z));n=0
    while L>1:
        L/=2;n+=1
        if n>12:return None
    Z=[[a/2**n for a in row] for row in Z]
    term=[[F(1),F(0)],[F(0),F(1)]]
    total=[row[:] for row in term]
    for j in range(1,13):
        term=[[t61.up(a/j) for a in row] for row in matrix_mul(term,Z)]
        total=[[t61.up(total[i][k]+term[i][k]) for k in range(2)] for i in range(2)]
    tail=t61.up(L**13/F(factorial(13))/(1-L/14))
    total=[[t61.up(a+tail) for a in row] for row in total]
    for _ in range(n):
        total=matrix_mul(total,total)
        if max(map(sum,total))>10**20:return None
    return total

def matrix_step(x,t,end,rates,mass,q,M):
    """Componentwise peak and endpoint bound for the two-band system."""
    if end<=t or len(q)!=2 or any(a not in MATRIX_CAPS for a in q):
        return None
    B,C,H,D,lam=matrix_constants(M)
    if B*q[1]>=1 or any(x[i]+mass[i]>=q[i] for i in range(2)):
        return None
    G0,C01,C10,G1=rates
    A=[[t61.up(G0-1+C*q[0]),t61.up(C01+C*q[1]/lam)],
       [t61.up(C10+H*q[0]),t61.up(G1+D*q[0]-(1-B*q[1])*lam)]]
    dt=end-t
    pos=[[max(F(0),A[i][j]) for j in range(2)] for i in range(2)]
    E=matrix_exp_positive(pos,dt)
    if E is None:return None
    peak=matrix_vec(E,[x[i]+mass[i] for i in range(2)])
    if any(peak[i]>=q[i] for i in range(2)):return None
    shift=max(F(0),-A[0][0],-A[1][1])
    Eshift=matrix_exp_positive([[A[i][j]+(shift if i==j else 0) for j in range(2)]
                                for i in range(2)],dt)
    if Eshift is None:return None
    homogeneous=matrix_vec(Eshift,x);driven=matrix_vec(E,mass)
    decay=t61.expneg(shift*dt)[1]
    endpoint=[min(peak[i],t61.up(decay*homogeneous[i]+driven[i])) for i in range(2)]
    return {'kind':'matrix_renewal','start':str(t),'end':str(end),
            'initial_bounds':list(map(str,x)),'caps':list(map(str,q)),
            'rates':list(map(str,rates)),'mass':list(map(str,mass)),
            'matrix':[[str(a) for a in row] for row in A],
            'high_reserve':str(1-B*q[1]),'peak':list(map(str,peak)),
            'endpoint':list(map(str,endpoint))}

def matrix_choose(x,t,end,rates,mass,M,check=lambda:None):
    B=matrix_constants(M)[0]
    lo=[q for q in MATRIX_CAPS if q>x[0]+mass[0]]
    hi=[q for q in MATRIX_CAPS if q>x[1]+mass[1] and B*q<1]
    # First feasible rectangle is sufficient; finite search is heuristic only.
    for q0 in lo:
        for q1 in hi:
            check()
            row=matrix_step(x,t,end,rates,mass,(q0,q1),M)
            if row is not None:return row
    return None

def matrix_interface(ref,dt,limit,M,check=lambda:None):
    exact=ns.vector_map()
    for (k,r,h,p),v in ref.items():
        check()
        if r:raise ValueError("expected polynomial")
        ns.accumulate(exact,(k,p),v,dt**h)
    exact=ns.clean(exact);nxt=renewal_round(exact,limit,check)
    difference=ns.combine((1,exact),(-1,nxt))
    squares=[F(0),F(0)]
    for (k,p),v in difference.items():
        squares[band(k,M)]+=ns.dot(k,k)*ns.dot(v,v)
    return nxt,[ns60.sqrt_upper(a) for a in squares]

def matrix_search(task,w,check):
    attempts=[]
    for degree,limit,max_step,M in MATRIX_POLICIES:
        trace=[];t=F(0);x=[F(0),F(0)];state=ns.initial(w);failure=None
        try:
            for stage in range(RENEWAL_MAX_STAGES+1):
                check()
                if stage>=2 and renewal_h1(state)<4:
                    m,g=renewal_tail(state,check)
                    total=ns60.sqrt_upper(sum(a*a for a in x))
                    row=renewal_choose(total,t,None,m,g,check)
                    if row is not None:
                        row.update(kind='heat_tail',initial_bounds=list(map(str,x)),initial_bound=str(total))
                        trace.append(row)
                        attempts.append({'degree':degree,'mode_limit':limit,'max_step':str(max_step),
                            'split':M,'completed_stages':stage,'reached':'infinity','last_interval':row})
                        return {'method':MATRIX_VERSION,'task_sha256':t61.digest(task),'degree':degree,
                                'mode_limit':limit,'max_step':str(max_step),'split':M,
                                'intervals':len(trace),'schedule':trace},attempts
                if stage==RENEWAL_MAX_STAGES:
                    failure={'reason':'STAGE_LIMIT','start':str(t)};break
                ref,defect=renewal_recipe(state,degree,limit,check)
                coeff=matrix_coefficients(ref,defect,M,check);best=None
                for j in range(6):
                    dt=max_step/2**j;end=t+dt
                    rates,mass=matrix_interval(coeff,dt)
                    row=matrix_choose(x,t,end,rates,mass,M,check)
                    if row is None:continue
                    nxt,jump=matrix_interface(ref,dt,limit,M,check)
                    carried=[t61.up(F(row['endpoint'][i])+jump[i]) for i in range(2)]
                    if carried[0]>=max(MATRIX_CAPS) or matrix_constants(M)[0]*carried[1]>=1:
                        continue
                    row.update(jumps=list(map(str,jump)),next_bounds=list(map(str,carried)),
                               reference_terms=len(ref),residual_terms=len(defect),next_modes=len(nxt))
                    best=(row,nxt,carried,end);break
                if best is None:
                    failure={'reason':'NO_MATRIX_RECTANGLE_CLOSED','start':str(t),
                             'initial_bounds':list(map(str,x)),'rates_at_smallest_step':list(map(str,rates)),
                             'mass_at_smallest_step':list(map(str,mass))}
                    break
                row,state,x,t=best;trace.append(row)
            attempts.append({'degree':degree,'mode_limit':limit,'max_step':str(max_step),'split':M,
                             'completed_stages':len(trace),'reached':str(t),
                             'carried_bounds':list(map(str,x)),
                             'last_interval':trace[-1] if trace else None,'failure':failure})
        except TimeoutError:
            attempts.append({'degree':degree,'mode_limit':limit,'max_step':str(max_step),'split':M,
                             'completed_stages':len(trace),'reached':str(t),'carried_bounds':list(map(str,x)),
                             'last_interval':trace[-1] if trace else None,'status':'DEADLINE'})
            break
        except ns.WorkLimit:
            attempts.append({'degree':degree,'mode_limit':limit,'max_step':str(max_step),'split':M,
                             'completed_stages':len(trace),'reached':str(t),'carried_bounds':list(map(str,x)),
                             'last_interval':trace[-1] if trace else None,'status':'FOURIER_WORK_LIMIT'})
    return None,attempts


# IRS-12: signed symmetric energy operator and rigorous infinite complement.
ENERGY_MATRIX_POLICIES=((4,32,F(1,128),1),(4,32,F(1,128),2),(3,24,F(1,128),1))

@lru_cache(maxsize=8192)
def energy_projection(k):
    s=ns.dot(k,k)
    if not s:raise ValueError("zero wavevector")
    return tuple(tuple(F(i==j)-F(k[i]*k[j],s) for j in range(3)) for i in range(3))

def energy_pair_squared(k,p,r,a):
    """Squared Frobenius norm of one projected real numerator.

    The normalized symmetric H1 block is -i N/(2 |k||p|).
    The numerator combines both directions BEFORE taking any norm.
    The imaginary reference phase obeys the same real numerator formula.
    """
    k2,p2=ns.dot(k,k),ns.dot(p,p)
    if not k2 or not p2:raise ValueError("zero wavevector")
    if tuple(k[i]-p[i] for i in range(3))!=r or ns.dot(r,a):
        raise ValueError("inconsistent shift")
    P,Q=energy_projection(k),energy_projection(p)
    c=(k2-p2)*ns.dot(a,p)
    # P N Q = c P Q + k²(Pa)(Qr)^T + p²(Pr)(Qa)^T.
    pa=tuple(ns.dot(row,a) for row in P);pr=tuple(ns.dot(row,r) for row in P)
    qa=tuple(ns.dot(row,a) for row in Q);qr=tuple(ns.dot(row,r) for row in Q)
    # Frobenius inner products of projected rank-one terms.
    pq2=1+F(ns.dot(k,p)**2,k2*p2)
    result=(c*c*pq2+k2*k2*ns.dot(pa,pa)*ns.dot(qr,qr)
            +p2*p2*ns.dot(pr,pr)*ns.dot(qa,qa)
            +2*c*k2*sum((pa[i]*ns.dot(Q[i],qr) for i in range(3)),F(0))
            +2*c*p2*sum((pr[i]*ns.dot(Q[i],qa) for i in range(3)),F(0))
            +2*k2*p2*ns.dot(pa,pr)*ns.dot(qr,qa))
    if result<0:raise ArithmeticError("negative projected Frobenius square")
    return result/(4*k2*p2)

def energy_matrix_coefficients(ref,defect,M,check=lambda:None):
    """All signed low-low and low-high blocks plus analytic high-high bound.

    Each coefficient at a given r,h combines real and imaginary components
    in a squared Frobenius norm. Every crossing is enumerated from its low
    endpoint. The high-high operator is controlled by the full strain bound.
    """
    from collections import defaultdict
    low=matrix_low_modes(M);lowset=set(low)
    grouped=defaultdict(lambda:[ns.ZERO,ns.ZERO])
    high=defaultdict(F);force=defaultdict(F);old=defaultdict(F)
    for (r,rate,h,phase),a in ref.items():
        check()
        if rate:raise ValueError("expected polynomial")
        grouped[r,h][phase]=a
        s=ns.dot(r,r);root=ns60.sqrt_upper(s);norm=ns60.sqrt_upper(ns.dot(a,a))
        high[h]+=(root+F(s,M+1))*norm
        old[h]+=(root+s)*norm
    ll=defaultdict(lambda:defaultdict(F))
    lh=defaultdict(lambda:defaultdict(F))
    hl=defaultdict(lambda:defaultdict(F))
    for (r,h),(a,b) in grouped.items():
        check()
        for p in low:
            k=tuple(p[i]+r[i] for i in range(3))
            if not any(k):continue
            z=ns60.sqrt_upper(energy_pair_squared(k,p,r,a)+energy_pair_squared(k,p,r,b))
            if not z:continue
            if k in lowset:
                ll[h][p]+=z
            else:
                lh[h][p]+=z;hl[h][k]+=z
    for (k,r,h,p),a in defect.items():
        check()
        if r:raise ValueError("expected polynomial defect")
        force[h]+=ns.dot(k,k)*ns.dot(a,a)
    return ll,lh,hl,dict(high),dict(old),{h:ns60.sqrt_upper(v) for h,v in force.items()}

def energy_matrix_interval(coeff,dt,M):
    """Uniform row bounds on the local interval, retaining mode-wise diffusion."""
    if dt<=0:raise ValueError("nonpositive interval")
    ll,lh,hl,high,old,force=coeff
    def rows(src):
        out={}
        for h,row in src.items():
            for k,v in row.items():
                out[k]=out.get(k,F(0))+v*dt**h
        return {k:t61.up(v) for k,v in out.items()}
    l=rows(ll);u=rows(lh);v=rows(hl)
    cross=ns60.sqrt_upper(max(u.values(),default=F(0))*max(v.values(),default=F(0)))
    Ghi=t61.up(sum((v*dt**h for h,v in high.items()),F(0)))
    Gold=t61.up(sum((v*dt**(h+1)/(h+1) for h,v in old.items()),F(0)))
    mass=t61.up(sum((v*dt**(h+1)/(h+1) for h,v in force.items()),F(0)))
    return l,cross,Ghi,Gold,mass

def energy_matrix_rate(interval,M,d):
    low,cross,Ghi,Gold,mass=interval
    L=max((low.get(k,F(0))-d*ns.dot(k,k) for k in matrix_low_modes(M)))
    H=Ghi-d*(M+1)**2
    # Exact 2x2 symmetric eigenvalue formula, rounded upward.
    mu=t61.up((L+H+ns60.sqrt_upper((L-H)**2+4*cross*cross))/2)
    return L,H,cross,mu

def energy_matrix_step(x,t,end,interval,q,M,N):
    if end<=t or q not in ADAPTIVE_CAPS or type(N) is not int or N not in ADAPTIVE_SPLITS:
        return None
    params=adaptive_parameters(q,N)
    if params is None:return None
    d,extra=params
    low,cross,Ghi,Gold,mass=interval
    if x+mass>=q:return None
    L,H,C,mu=energy_matrix_rate(interval,M,d)
    dt=end-t;rate=t61.up(mu+extra)
    g=t61.up(max(F(0),rate)*dt)
    e=exp_upper(g)
    if e is None:return None
    peak=t61.up((x+mass)*e)
    # Preserve the sign of the logarithmic norm at the endpoint.
    decay=t61.expneg(max(F(0),-rate)*dt)[1]
    endpoint=t61.up((x*decay+mass)*e)
    # Intersect the two sufficient bounds; if the old interval is valid,
    # it independently bounds the same norm, with the same q and split.
    oldrow=adaptive_step(x,t,end,mass,Gold,q,N)
    if oldrow is not None:
        peak=min(peak,F(oldrow['peak']))
        endpoint=min(endpoint,F(oldrow['endpoint']))
    if not peak<q:return None
    return {'kind':'energy_matrix_renewal','start':str(t),'end':str(end),
            'initial_bound':str(x),'cap':str(q),'split':N,'reserve':str(d),
            'extra_rate':str(extra),'matrix':[[str(L),str(C)],[str(C),str(H)]],
            'mu_upper':str(mu),'rate_upper':str(rate),'mass':str(mass),
            'old_growth':str(Gold),'peak':str(peak),'endpoint':str(endpoint),
            'scalar_peak':oldrow['peak'] if oldrow is not None else None}

def energy_matrix_choose(x,t,end,interval,M,check=lambda:None):
    best=None;score=None
    for q in ADAPTIVE_CAPS:
        if q<=x+interval[-1]:continue
        for N in ADAPTIVE_SPLITS:
            check()
            row=energy_matrix_step(x,t,end,interval,q,M,N)
            if row is None:continue
            s=(F(row['endpoint']),F(row['peak']),q,N)
            if score is None or s<score:best,score=row,s
    return best

def energy_matrix_search(task,w,check,triad=False):
    attempts=[]
    for degree,limit,max_step,M in ENERGY_MATRIX_POLICIES:
        trace=[];t=F(0);x=F(0);state=ns.initial(w);failure=None
        try:
            for stage in range(RENEWAL_MAX_STAGES+1):
                check()
                if stage>=2 and renewal_h1(state)<4:
                    m,g=renewal_tail(state,check)
                    row=renewal_choose(x,t,None,m,g,check)
                    if row is not None:
                        row.update(kind='heat_tail',initial_bound=str(x))
                        trace.append(row)
                        attempts.append({'degree':degree,'mode_limit':limit,'max_step':str(max_step),
                            'matrix_split':M,'completed_stages':stage,'reached':'infinity','last_interval':row})
                        return {'method':TRIAD_VERSION if triad else ENERGY_MATRIX_VERSION,'task_sha256':t61.digest(task),'degree':degree,
                                'mode_limit':limit,'max_step':str(max_step),'matrix_split':M,
                                'intervals':len(trace),'schedule':trace},attempts
                if stage==RENEWAL_MAX_STAGES:
                    failure={'reason':'STAGE_LIMIT','start':str(t)};break
                ref,defect=renewal_recipe(state,degree,limit,check)
                coeff=energy_matrix_coefficients(ref,defect,M,check);best=None
                for j in range(6):
                    dt=max_step/2**j;end=t+dt
                    interval=energy_matrix_interval(coeff,dt,M)
                    row=(triad_choose(x,t,end,interval,M,check) if triad else
                         energy_matrix_choose(x,t,end,interval,M,check))
                    if row is None:continue
                    nxt,jump=renewal_endpoint(ref,dt,limit,check)
                    carried=t61.up(F(row['endpoint'])+jump)
                    if carried>=max(ADAPTIVE_CAPS):continue
                    row.update(jump=str(jump),next_bound=str(carried),reference_terms=len(ref),
                               residual_terms=len(defect),next_modes=len(nxt))
                    best=(row,nxt,carried,end);break
                if best is None:
                    failure={'reason':'NO_SIGNED_ENERGY_CAP_CLOSED','start':str(t),
                             'initial_bound':str(x),'mass_at_smallest_step':str(interval[-1]),
                             'old_growth_at_smallest_step':str(interval[-2])}
                    break
                row,state,x,t=best;trace.append(row)
            attempts.append({'degree':degree,'mode_limit':limit,'max_step':str(max_step),'matrix_split':M,
                             'completed_stages':len(trace),'reached':str(t),'carried_bound':str(x),
                             'matrix_better_rows':sum(r['scalar_peak'] is None or F(r['peak'])<F(r['scalar_peak']) for r in trace),
                             **({'triad_rows':sum(r['kind']=='triad_renewal' for r in trace),
                                 'max_extra_rate':str(max((F(r['extra_rate']) for r in trace),default=F(0)))} if triad else {}),
                             'last_interval':trace[-1] if trace else None,'failure':failure})
        except TimeoutError:
            attempts.append({'degree':degree,'mode_limit':limit,'max_step':str(max_step),'matrix_split':M,
                             'completed_stages':len(trace),'reached':str(t),'carried_bound':str(x),
                             'last_interval':trace[-1] if trace else None,'status':'DEADLINE'})
            break
        except ns.WorkLimit:
            attempts.append({'degree':degree,'mode_limit':limit,'max_step':str(max_step),'matrix_split':M,
                             'completed_stages':len(trace),'reached':str(t),'carried_bound':str(x),
                             'last_interval':trace[-1] if trace else None,'status':'FOURIER_WORK_LIMIT'})
    return None,attempts


# IRS-13: exact signed triad ledger and an analytic bound for every triad,
# including the infinite high-frequency complement.
TRIAD_SPLITS=(0,1,2,4,6,8,12,16,24,32)

def triad_ledger(state,M=1,check=lambda:None):
    """Exact signed nonlinear modal energy exchange, grouped by triad.

    Each record combines a closed wavevector triple and its conjugate.
    Projection can be removed in the energy pairing with the solenoidal
    target. Nonzero phase terms use the existing Fourier convolution sign.
    This finite ledger diagnoses a supplied state, not unknown PDE modes.
    """
    from collections import defaultdict
    groups=defaultdict(lambda:defaultdict(F))
    for (p,ph),a in state.items():
        check()
        for (q,ps),b in state.items():
            k=tuple(p[i]+q[i] for i in range(3))
            if k==ns.ZERO:continue
            factor=ns.dot(a,q)
            if not factor:continue
            j=(ph+ps-1)%4
            target=state.get((k,j%2))
            if target is None:continue
            val=(-factor if j>=2 else factor)*ns.dot(b,target)
            if not val:continue
            tri=tuple(sorted((p,q,tuple(-i for i in k))))
            reverse=tuple(sorted(tuple(-i for i in r) for r in tri))
            key=min(tri,reverse);wave=max(k,tuple(-i for i in k))
            groups[key][wave]+=val
    records=[]
    for key,transfers in sorted(groups.items()):
        if sum(transfers.values())!=0:
            raise ArithmeticError("triad kinetic energy does not close")
        if not any(transfers.values()):continue
        records.append({'waves':[list(k) for k in key],
                        'high_legs':sum(band(k,M) for k in key),
                        'nonplanar':any(k[2] for k in key),
                        'transfers':[{'k':list(k),'energy_rate':str(v)}
                                     for k,v in sorted(transfers.items())],
                        'energy_sum':'0',
                        'h1_production':str(sum(ns.dot(k,k)*v for k,v in transfers.items()))})
    return records

@lru_cache(None)
def triad_constants(M):
    """Return B_M (high velocity l-infinity), C_M (mixed vorticity triads).

    Finite squared wave sums through cube radius 32 plus an analytic
    cell-integral exterior tail. No actual Fourier modes are dropped.
    """
    from collections import Counter
    if type(M) is not int or M not in TRIAD_SPLITS:
        raise ValueError("triad split")
    K=32;counts=Counter()
    for i in range(K+1):
        for j in range(K+1):
            for k in range(K+1):
                if max(i,j,k)<=M:continue
                counts[i*i+j*j+k*k]+=(2 if i else 1)*(2 if j else 1)*(2 if k else 1)
    finite=sum((F(ceil(F(n*10**10,s*s)),10**10) for s,n in counts.items()),F(0))
    # Each unit cell centered at |k|_inf>K lies outside radius K+1/2.
    # |x| <= (1+1/(K+1)) |k| throughout that cell. Integrate |x|^-4
    # outside that sphere, using pi < 22/7.
    tail=F(88,7)/(K+F(1,2))*(1+F(1,K+1))**4
    n=(2*M+1)**3-1
    B=ns60.sqrt_upper(finite+tail)
    C=ns60.sqrt_upper(F(n,4))+ns60.sqrt_upper(F(5*n,8))
    return B,C

@lru_cache(None)
def triad_parameters(q,N):
    B,C=triad_constants(N)
    d=1-B*q
    if d<=0:return None
    return d,C*q

def triad_step(x,t,end,interval,q,M,N):
    """H1 bound with the all-high triads paid by viscosity, mixed by X³."""
    if end<=t or q not in ADAPTIVE_CAPS or type(N) is not int or N not in TRIAD_SPLITS:
        return None
    params=triad_parameters(q,N)
    if params is None:return None
    d,extra=params
    low,cross,Ghi,Gold,mass=interval
    if x+mass>=q:return None
    L,H,C,mu=energy_matrix_rate(interval,M,d)
    dt=end-t;rate=t61.up(mu+extra)
    e=exp_upper(t61.up(max(F(0),rate)*dt))
    if e is None:return None
    peak=t61.up((x+mass)*e)
    decay=t61.expneg(max(F(0),-rate)*dt)[1]
    endpoint=t61.up((x*decay+mass)*e)
    oldrow=adaptive_step(x,t,end,mass,Gold,q,N) if N in ADAPTIVE_SPLITS else None
    if oldrow is not None:
        peak=min(peak,F(oldrow['peak']))
        endpoint=min(endpoint,F(oldrow['endpoint']))
    if not peak<q:return None
    B,mixed=triad_constants(N)
    previous=adaptive_parameters(q,N) if N in ADAPTIVE_SPLITS else None
    return {'kind':'triad_renewal','start':str(t),'end':str(end),
            'initial_bound':str(x),'cap':str(q),'split':N,'reserve':str(d),
            'extra_rate':str(extra),'high_B':str(B),'mixed_C':str(mixed),
            'old_extra_same_split':str(previous[1]) if previous is not None else None,
            'matrix':[[str(L),str(C)],[str(C),str(H)]],
            'mu_upper':str(mu),'rate_upper':str(rate),'mass':str(mass),
            'old_growth':str(Gold),'peak':str(peak),'endpoint':str(endpoint),
            'scalar_peak':oldrow['peak'] if oldrow is not None else None}

def triad_choose(x,t,end,interval,M,check=lambda:None):
    # Preserve the established IRS-12 option on exactly the same reference.
    best=energy_matrix_choose(x,t,end,interval,M,check)
    score=(F(best['endpoint']),F(best['peak'])) if best is not None else None
    for q in ADAPTIVE_CAPS:
        if q<=x+interval[-1]:continue
        for N in TRIAD_SPLITS:
            check()
            row=triad_step(x,t,end,interval,q,M,N)
            if row is None:continue
            s=(F(row['endpoint']),F(row['peak']))
            if score is None or s<=score:best,score=row,s
    return best


# IRS-14: compactify the whole half-line with z=exp(-t/2).
# No time partitions, time-step propagation, or restarted error bounds.
CONTINUOUS_RECIPES=((-1,24),(1,24),(2,24),(3,24),(4,32))
CONTINUOUS_SHAPES=((0,1),(1,1),(2,1),(4,1),(8,1),(2,2),(4,2),(8,2),(2,4),(4,4),(8,4),(2,8))
CONTINUOUS_AMPS=tuple(map(F,('1/4096','1/1024','1/256','1/128','1/64','1/32','1/16','3/32','1/8','3/16','1/4','3/8','1/2','3/4','1')))
CONTINUOUS_ELEVATIONS=(0,32,64,128)

def poly_add(*parts):
    out=[F(0)]*max(map(len,parts),default=1)
    for p in parts:
        for i,a in enumerate(p):out[i]+=a
    while len(out)>1 and not out[-1]:out.pop()
    return out

def poly_scale(p,a):return [a*v for v in p]

def poly_mul(a,b):
    out=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):out[i+j]+=x*y
    return out

def poly_eval(p,z):
    a=F(0)
    for v in reversed(p):a=a*z+v
    return a

def bernstein(p,degree):
    from math import comb
    if degree<len(p)-1:raise ValueError("Bernstein degree")
    return [sum((F(comb(j,h),comb(degree,h))*p[h]
                 for h in range(min(j+1,len(p)))),F(0)) for j in range(degree+1)]

def bernstein_power(b):
    from math import comb
    n=len(b)-1
    out=[F(0)]*(n+1)
    for j,c in enumerate(b):
        for h in range(n-j+1):
            out[j+h]+=c*comb(n,j)*comb(n-j,h)*(-1)**h
    return out

def compact_at_one(field):
    out=ns.vector_map()
    for (k,r,h,p),v in field.items():
        if r:raise ValueError("expected compactified polynomial")
        ns.accumulate(out,(k,p),v,F(1))
    return ns.clean(out)

def compact_recipe(w,degree,limit,check=lambda:None):
    """U(z)=z² times a finite polynomial, exact initial value at z=1.

    Heat is a control recipe. Other candidates match Taylor coefficients
    at s=1-z=0 with bounded solenoidal reference support. Their full
    residual is recomputed after rounding, projection and conversion.
    """
    from math import comb
    if (degree,limit) not in CONTINUOUS_RECIPES:raise ValueError("compact recipe")
    state=ns.initial(w)
    if degree==-1:
        if any(ns.dot(k,k)>12 for k,p in state):
            raise ns.WorkLimit("compact heat degree limit")
        ref={(k,0,2*ns.dot(k,k),p):v for (k,p),v in state.items()}
    else:
        cs=[state];lifts=[renewal_lift(state)];nonlinear=[]
        for j in range(degree):
            check()
            nonlinear.append(ns.combine(*[(1,ns.initial(ns60.nonlinear(lifts[i],lifts[j-i],check)))
                                           for i in range(j+1)]))
            heat={key:tuple((1+F(j,2)-ns.dot(key[0],key[0]))*a for a in v)
                  for key,v in cs[-1].items()}
            rhs=ns.combine((1,heat),(1,nonlinear[j]),
                           (-2,nonlinear[j-1] if j>=1 else {}),
                           (1,nonlinear[j-2] if j>=2 else {}))
            nxt=renewal_round(ns.combine((F(2,j+1),rhs)),limit,check)
            cs.append(nxt);lifts.append(renewal_lift(nxt))
        terms=ns.vector_map()
        for j,c in enumerate(cs):
            for (k,p),v in c.items():
                for h in range(j+1):
                    ns.accumulate(terms,(k,0,h+2,p),v,(-1)**h*comb(j,h))
        ref=ns.clean(terms)
    if compact_at_one(ref)!=state:raise ArithmeticError("initial mismatch")
    if any(k==ns.ZERO or r or h<2 or ns.dot(k,v) or
           ref.get((tuple(-i for i in k),r,h,p))!=tuple((-1)**p*x for x in v)
           for (k,r,h,p),v in ref.items()):
        raise ArithmeticError("invalid compact reference")
    linear={key:tuple((F(key[2],2)-ns.dot(key[0],key[0]))*x for x in v)
            for key,v in ref.items()}
    # d/dt=-z/2 d/dz. Every convolution is retained.
    defect=ns.combine((1,ns60.nonlinear(ref,ref,check)),(1,linear))
    return ref,defect

def compact_bern_fields(field,check=lambda:None):
    """Exact Bernstein vector coefficients of field/z² on [0,1]."""
    from math import comb
    if any(r or h<2 for (k,r,h,p) in field):raise ValueError("missing z² factor")
    d=max((h-2 for k,r,h,p in field),default=0)
    if d>48:raise ns.WorkLimit("compact envelope degree limit")
    out=[]
    for j in range(d+1):
        check()
        row=ns.vector_map()
        for (k,r,h,p),v in field.items():
            if h-2<=j:
                ns.accumulate(row,(k,p),v,F(comb(j,h-2),comb(d,h-2)))
        out.append(ns.clean(row))
    return out

def compact_envelopes(ref,defect,mode,check=lambda:None):
    """G(z)<=z² g(z) and F(z)<=z² f(z), nonnegative Bernstein envelopes.

    Convexity of the norms makes the coefficient norm bounds valid at
    every real z, including between all sample points.
    """
    if mode not in ("strain","signed"):raise ValueError("compact envelope mode")
    g=[];f=[]
    for state in compact_bern_fields(ref,check):
        check()
        a=sum(((ns60.sqrt_upper(ns.dot(k,k))+ns.dot(k,k))*ns60.sqrt_upper(ns.dot(v,v))
               for (k,p),v in state.items()),F(0))
        if mode=="signed":
            interval=energy_matrix_interval(energy_matrix_coefficients(renewal_lift(state),{},1,check),F(1),1)
            mu=energy_matrix_rate(interval,1,F(0))[3]
            a=min(a,max(F(0),mu))
        g.append(t61.up(a))
    for state in compact_bern_fields(defect,check):
        check();f.append(t61.up(renewal_h1(state)))
    return g,f

def compact_barrier(q,a,r):
    """b(z)=z P(z), P=q*(1+a*(1-z))**r."""
    if q not in CONTINUOUS_AMPS or type(a) is not int or type(r) is not int or (a,r) not in CONTINUOUS_SHAPES:
        raise ValueError("compact barrier")
    P=[q]
    for i in range(r):P=poly_mul(P,[F(1+a),F(-a)])
    return P

def compact_certificate_row(g,f,q,a,r,N,elevate):
    if type(N) is not int or N not in TRIAD_SPLITS:return None
    if type(elevate) is not int or elevate not in CONTINUOUS_ELEVATIONS:return None
    P=compact_barrier(q,a,r);b=[F(0)]+P
    bmax=max(bernstein(b,32))
    B,C=triad_constants(N)
    if B*bmax>=1:return None
    # b'(t)-[(G-1)b+(B+C)b²+F], divided by z.
    # P is strictly positive on [0,1]; b(0 in physical time)=q.
    margin=poly_add([F(1-i,2)*v for i,v in enumerate(P)],
                   [F(0),F(0)]+poly_scale(poly_mul(bernstein_power(g),P),-1),
                   [F(0)]+poly_scale(poly_mul(P,P),-(B+C)),
                   [F(0)]+poly_scale(bernstein_power(f),-1))
    degree=max(len(margin)-1,elevate)
    lower=min(bernstein(margin,degree))
    if lower<0:return None
    return {'q':str(q),'shape_a':a,'shape_r':r,'split':N,'elevation':elevate,
            'actual_degree':degree,'barrier_max_upper':str(bmax),
            'reserve':str(1-B*bmax),'margin_lower':str(lower),
            'B':str(B),'C':str(C),'G_coefficients':list(map(str,g)),
            'F_coefficients':list(map(str,f))}

def continuous_search(task,w,check):
    attempts=[]
    try:
        for degree,limit in CONTINUOUS_RECIPES:
            check()
            try:ref,defect=compact_recipe(w,degree,limit,check)
            except ns.WorkLimit:
                attempts.append({'degree':degree,'mode_limit':limit,'status':'FOURIER_WORK_LIMIT'})
                continue
            for mode in ("strain","signed"):
                check()
                g,f=compact_envelopes(ref,defect,mode,check)
                gp,fp=bernstein_power(g),bernstein_power(f)
                # A sample may only REJECT a candidate. Acceptance requires
                # nonnegative Bernstein coefficients over the entire interval.
                zs=(F(0),F(1,4),F(1,2),F(3,4),F(1))
                values=[(z,poly_eval(gp,z),poly_eval(fp,z)) for z in zs]
                tested=0;sample_pass=0;best=None
                for a,r in CONTINUOUS_SHAPES:
                    check()
                    for q in CONTINUOUS_AMPS:
                        P=compact_barrier(q,a,r)
                        bmax=max(bernstein([F(0)]+P,32))
                        pd=[F(1-i,2)*v for i,v in enumerate(P)]
                        base=[(poly_eval(pd,z)-z*z*G*poly_eval(P,z)-z*R,
                               z*poly_eval(P,z)**2) for z,G,R in values]
                        for N in TRIAD_SPLITS:
                            check()
                            B,C=triad_constants(N)
                            if B*bmax>=1:continue
                            tested+=1
                            minimum=min(v-(B+C)*s for v,s in base)
                            if best is None or minimum>best:best=minimum
                            if minimum<0:continue
                            sample_pass+=1
                            for elevation in CONTINUOUS_ELEVATIONS:
                                row=compact_certificate_row(g,f,q,a,r,N,elevation)
                                if row is not None:
                                    attempts.append({'degree':degree,'mode_limit':limit,'envelope':mode,
                                        'tested':tested,'sample_pass':sample_pass,'status':'PASS',
                                        'reference_terms':len(ref),'residual_terms':len(defect),
                                        'margin_lower':row['margin_lower']})
                                    return {'method':CONTINUOUS_VERSION,'task_sha256':t61.digest(task),
                                            'degree':degree,'mode_limit':limit,'envelope':mode,
                                            'proof':row},attempts
                attempts.append({'degree':degree,'mode_limit':limit,'envelope':mode,'tested':tested,
                                 'sample_pass':sample_pass,'best_sample_minimum':str(best) if best is not None else None,
                                 'G_at_initial_upper':str(g[-1]),'F_at_initial_upper':str(f[-1]),
                                 'G_max_coefficient':str(max(g)),'F_max_coefficient':str(max(f)),
                                 'reference_terms':len(ref),'residual_terms':len(defect),
                                 'status':'NO_CONTINUOUS_BARRIER'})
    except TimeoutError:
        attempts.append({'status':'DEADLINE'})
    except ns.WorkLimit:
        attempts.append({'status':'FOURIER_WORK_LIMIT'})
    return None,attempts


# IRS-15: global rational reference and rational supersolution.
# Everything is reconstructed in the compact coordinate z=exp(-t/2).
RATIONAL_RECIPES=((1,24,4),(1,24,16),(1,24,64),(2,24,4),(2,24,16),
                  (2,24,64),(3,24,16),(3,24,64),(-1,24,0))
RATIONAL_SHAPES=tuple((a,0,r) for a,r in CONTINUOUS_SHAPES)+(
    (16,4,1),(64,16,1),(256,64,1),(64,16,2),(256,64,2),(256,128,4))

def poly_derivative(p):
    return [i*p[i] for i in range(1,len(p))] or [F(0)]

def poly_pow(p,n):
    out=[F(1)]
    for _ in range(n):out=poly_mul(out,p)
    return out

def field_poly_mul(field,poly,check=lambda:None):
    out=ns.vector_map()
    for (k,r,h,p),v in field.items():
        check()
        if r:raise ValueError("expected compact polynomial")
        for j,a in enumerate(poly):
            if a:ns.accumulate(out,(k,0,h+j,p),v,a)
    return ns.clean(out)

def field_z_derivative(field):
    out=ns.vector_map()
    for (k,r,h,p),v in field.items():
        if r:raise ValueError("expected compact polynomial")
        if h:ns.accumulate(out,(k,0,h-1,p),v,h)
    return ns.clean(out)

def rational_reference_defect(P,D,check=lambda:None):
    # D² R = B(P,P)+(z/2)(P_z D-P D_z)+D ΔP.
    deriv=ns.combine((1,field_poly_mul(field_z_derivative(P),D,check)),
                     (-1,field_poly_mul(P,poly_derivative(D),check)))
    deriv={(k,r,h+1,p):tuple(x/2 for x in v) for (k,r,h,p),v in deriv.items()}
    lap={key:tuple(-ns.dot(key[0],key[0])*x for x in v) for key,v in P.items()}
    return ns.combine((1,ns60.nonlinear(P,P,check)),(1,deriv),(1,field_poly_mul(lap,D,check)))

def rational_recipe(w,degree,limit,c,check=lambda:None):
    """P/D: exact heat plus a rational, locally matched nonlinear correction."""
    from math import comb
    if any(type(x) is not int for x in (degree,limit,c)) or (degree,limit,c) not in RATIONAL_RECIPES:
        raise ValueError("rational recipe")
    heat,_=compact_recipe(w,-1,24,check)
    if degree==-1:
        P,D=heat,[F(1)]
    else:
        compact,_=compact_recipe(w,degree,limit,check)
        corr=ns.combine((1,compact),(-1,heat))
        # Extract coefficients in s=1-z of (compact-heat)/z² through degree.
        ds=[F(comb(degree,j)*c**j) for j in range(degree+1)]
        D=poly_pow([F(1+c),F(-c)],degree)
        cs=[ns.vector_map() for _ in range(degree+1)]
        for (k,r,h,p),v in corr.items():
            check()
            if r or h<2:raise ValueError("invalid correction")
            for j in range(min(h-2,degree)+1):
                ns.accumulate(cs[j],(k,p),v,(-1)**j*comb(h-2,j))
        if ns.clean(cs[0]):raise ArithmeticError("nonzero initial correction")
        terms=ns.vector_map()
        # Truncate D(s)*correction(s) only in the reference generator.
        for j in range(1,degree+1):
            coeff=ns.combine(*[(ds[j-i],ns.clean(cs[i])) for i in range(1,j+1)])
            for (k,p),v in coeff.items():
                for h in range(j+1):
                    ns.accumulate(terms,(k,0,h+2,p),v,(-1)**h*comb(j,h))
        P=ns.combine((1,field_poly_mul(heat,D,check)),(1,ns.clean(terms)))
    if poly_eval(D,F(1))!=1 or min(bernstein(D,len(D)-1))<=0:
        raise ArithmeticError("unproved positive denominator")
    if compact_at_one(P)!=ns.initial(w):
        raise ArithmeticError("rational initial mismatch")
    if any(k==ns.ZERO or r or h<2 or ns.dot(k,v) or
           P.get((tuple(-i for i in k),r,h,p))!=tuple((-1)**p*x for x in v)
           for (k,r,h,p),v in P.items()):
        raise ArithmeticError("invalid rational reference")
    return P,D,rational_reference_defect(P,D,check)

def positive_ratio_upper(p,d,degree=0):
    """Upper bound of p(z)/d(z), with strictly positive Bernstein d."""
    n=max(degree,len(p)-1,len(d)-1)
    pb,db=bernstein(p,n),bernstein(d,n)
    if min(db)<=0:raise ValueError("denominator not proved positive")
    return max(x/y for x,y in zip(pb,db))

@lru_cache(None)
def rational_shape(a,c,r):
    if any(type(v) is not int for v in (a,c,r)) or (a,c,r) not in RATIONAL_SHAPES:
        raise ValueError("rational barrier shape")
    K=poly_pow([F(1+a),F(-a)],r)
    E=poly_pow([F(1+c),F(-c)],r)
    peak=positive_ratio_upper([F(0)]+K,E,32)
    return K,E,peak

def rational_margin(gp,fp,D,K,E,B,C):
    D2=poly_mul(D,D); E2=poly_mul(E,E)
    # D² E² times [b'-(G-1)b-(B+C)b²-F]/z
    diff=poly_add(poly_mul([F(1-i)*v for i,v in enumerate(K)],E),
                  [F(0)]+poly_mul(K,poly_derivative(E)))
    return poly_add(poly_scale(poly_mul(D2,diff),F(1,2)),
                    [F(0),F(0)]+poly_scale(poly_mul(poly_mul(poly_mul(gp,K),D),E),-1),
                    [F(0)]+poly_scale(poly_mul(poly_mul(K,K),D2),-(B+C)),
                    [F(0)]+poly_scale(poly_mul(fp,E2),-1))

def rational_certificate_row(g,f,D,q,a,c,r,N,elevate):
    if q not in CONTINUOUS_AMPS or type(N) is not int or N not in TRIAD_SPLITS:return None
    if type(elevate) is not int or elevate not in CONTINUOUS_ELEVATIONS:return None
    K,E,pmax=rational_shape(a,c,r)
    K=poly_scale(K,q);bmax=q*pmax
    dmin=min(bernstein(D,len(D)-1));emin=min(bernstein(E,len(E)-1))
    if dmin<=0 or emin<=0:return None
    B,C=triad_constants(N)
    if B*bmax>=1:return None
    margin=rational_margin(bernstein_power(g),bernstein_power(f),D,K,E,B,C)
    deg=max(len(margin)-1,elevate)
    lower=min(bernstein(margin,deg))
    if lower<0:return None
    return {'q':str(q),'shape_a':a,'shape_c':c,'shape_r':r,'split':N,'elevation':elevate,
            'actual_degree':deg,'barrier_max_upper':str(bmax),'reserve':str(1-B*bmax),
            'margin_lower':str(lower),'D_lower':str(dmin),'E_lower':str(emin),
            'D_coefficients':list(map(str,D)),'E_coefficients':list(map(str,E)),
            'B':str(B),'C':str(C),'G_coefficients':list(map(str,g)),'F_coefficients':list(map(str,f))}

def rational_search(task,w,check):
    attempts=[]
    try:
        for degree,limit,c in RATIONAL_RECIPES:
            check()
            try:P,D,R=rational_recipe(w,degree,limit,c,check)
            except ns.WorkLimit:
                attempts.append({'degree':degree,'mode_limit':limit,'denominator_scale':c,'status':'FOURIER_WORK_LIMIT'})
                continue
            D2=poly_mul(D,D)
            for mode in ("strain","signed"):
                check()
                g,f=compact_envelopes(P,R,mode,check)
                gp,fp=bernstein_power(g),bernstein_power(f)
                # Sampling is solely a rejection screen, never the certificate.
                zs=(F(0),F(1,4),F(1,2),F(3,4),F(7,8),F(15,16),F(63,64),F(1))
                vals=[(z,poly_eval(gp,z)/poly_eval(D,z),poly_eval(fp,z)/poly_eval(D2,z)) for z in zs]
                tested=0;passed=0;best=None
                for a,bc,r in RATIONAL_SHAPES:
                    check();K0,E,pmax=rational_shape(a,bc,r)
                    der=poly_add(poly_mul([F(1-i)*v for i,v in enumerate(K0)],E),
                                 [F(0)]+poly_mul(K0,poly_derivative(E)))
                    # Pointwise normalized margin before clearing denominators.
                    base=[]
                    for z,G,F0 in vals:
                        e=poly_eval(E,z);k=poly_eval(K0,z)
                        base.append((poly_eval(der,z)/(2*e*e)-z*z*G*k/e,
                                     z*(k/e)**2,z*F0))
                    for q in CONTINUOUS_AMPS:
                        for N in TRIAD_SPLITS:
                            check();B,C=triad_constants(N)
                            if B*q*pmax>=1:continue
                            tested+=1
                            minimum=min(q*v-(B+C)*q*q*s-rhs for v,s,rhs in base)
                            if best is None or minimum>best:best=minimum
                            if minimum<0:continue
                            passed+=1
                            for elevation in CONTINUOUS_ELEVATIONS:
                                row=rational_certificate_row(g,f,D,q,a,bc,r,N,elevation)
                                if row is not None:
                                    attempts.append({'degree':degree,'mode_limit':limit,'denominator_scale':c,
                                        'envelope':mode,'tested':tested,'sample_pass':passed,'status':'PASS',
                                        'reference_terms':len(P),'residual_terms':len(R),'margin_lower':row['margin_lower']})
                                    return {'method':RATIONAL_VERSION,'task_sha256':t61.digest(task),
                                            'degree':degree,'mode_limit':limit,'denominator_scale':c,
                                            'envelope':mode,'proof':row},attempts
                attempts.append({'degree':degree,'mode_limit':limit,'denominator_scale':c,'envelope':mode,
                                 'tested':tested,'sample_pass':passed,
                                 'best_sample_minimum':str(best) if best is not None else None,
                                 'G_at_initial_upper':str(g[-1]),'F_at_initial_upper':str(f[-1]),
                                 'G_ratio_upper':str(t61.up(positive_ratio_upper(gp,D,32))),
                                 'F_ratio_upper':str(t61.up(positive_ratio_upper(fp,D2,32))),
                                 'sampled_F_envelope_max':str(max(z*z*R for z,G,R in vals)),
                                 'reference_terms':len(P),'residual_terms':len(R),'status':'NO_RATIONAL_BARRIER'})
    except TimeoutError:
        attempts.append({'status':'DEADLINE'})
    except ns.WorkLimit:
        attempts.append({'status':'FOURIER_WORK_LIMIT'})
    return None,attempts


# IRS-16: global numerical candidate search, followed by exact all-time replay.
# The numerical optimizer is never called by the verifier.
OPTIMIZED_POLICIES=((4,12,8),(4,18,4),(1,0,0))
OPTIMIZED_GRID=10**9

def optimized_support(w,limit,check=lambda:None):
    state=ns.initial(w)
    if any(p!=1 for k,p in state):
        return []
    initial={k for k,p in state if k>ns.ZERO}
    ref,_=renewal_recipe(state,3,24,check)
    scores={}
    for (k,r,h,p),v in ref.items():
        if k>ns.ZERO and max(map(abs,k))<=16:
            scores[k]=scores.get(k,F(0))+ns.dot(k,k)*ns.dot(v,v)*F(1,16)**(2*h)
    ranked=sorted((k for k in scores if k not in initial),key=lambda k:(-scores[k],k))
    if len(initial)>limit:return []
    return sorted(initial|set(ranked[:limit-len(initial)]))

def optimized_recipe(w,degree,limit,c,coefficients,check=lambda:None,policies=OPTIMIZED_POLICIES):
    """Reconstruct an arbitrary bounded rational candidate, not the search."""
    from math import comb
    if any(type(x) is not int for x in (degree,limit,c)) or (degree,limit,c) not in policies:
        raise ValueError("optimized policy")
    if type(coefficients) is not list or len(coefficients)>limit:
        raise ValueError("coefficient list")
    H,_=compact_recipe(w,-1,24,check)
    D=poly_pow([F(1+c),F(-c)],degree)
    P=field_poly_mul(H,D,check)
    terms=ns.vector_map();previous=ns.ZERO
    # r=(1+c)(1-z)/(1+c(1-z)); 1-r=z/(1+c(1-z)).
    for row in coefficients:
        check()
        if type(row) is not dict or set(row)!={"k","values"}:
            raise ValueError("coefficient row")
        if type(row["k"]) is not list or len(row["k"])!=3 or any(type(x) is not int or abs(x)>16 for x in row["k"]):
            raise ValueError("wavevector")
        k=tuple(row["k"])
        if k<=previous:raise ValueError("unordered or nonpositive wavevector")
        previous=k
        values=row["values"]
        if type(values) is not list or len(values)!=degree:raise ValueError("coefficient degree")
        pivot=max(range(3),key=lambda i:abs(k[i]));other=[i for i in range(3) if i!=pivot]
        for j,pair in enumerate(values,1):
            if type(pair) is not list or len(pair)!=2 or any(type(x) is not int or abs(x)>10**12 for x in pair):
                raise ValueError("coefficient bounds")
            v=[F(0)]*3
            for i,n in zip(other,pair):v[i]=F(n,OPTIMIZED_GRID)
            v[pivot]=-sum(k[i]*v[i] for i in other)/k[pivot]
            # z² D B_{j,d}(r), where D is the common denominator power.
            poly=[F(0)]*(degree-j+2)+poly_scale(poly_pow([F(1+c),F(-(1+c))],j),comb(degree,j))
            for h,a in enumerate(poly):
                if a:
                    ns.accumulate(terms,(k,0,h,1),v,a)
                    ns.accumulate(terms,(tuple(-i for i in k),0,h,1),v,-a)
    P=ns.combine((1,P),(1,ns.clean(terms)))
    if compact_at_one(P)!=ns.initial(w) or poly_eval(D,F(1))!=1:
        raise ArithmeticError("optimized initial mismatch")
    if min(bernstein(D,len(D)-1))<=0:
        raise ArithmeticError("nonpositive denominator")
    if any(k==ns.ZERO or r or h<2 or ns.dot(k,v) or
           P.get((tuple(-i for i in k),r,h,p))!=tuple((-1)**p*x for x in v)
           for (k,r,h,p),v in P.items()):
        raise ArithmeticError("optimized reference not real solenoidal")
    R=rational_reference_defect(P,D,check)
    return P,D,R

def optimized_candidate(w,degree,limit,c,check=lambda:None):
    """Fit a rational Fourier reference on the entire compact time domain.

    Fit only odd (sine) corrections, as appropriate to the original stress
    case. The complete pair-sum support, including modes outside the candidate
    support, contributes to the sampled objective. The exact verifier ignores
    the numerical objective and reconstructs every residual coefficient.
    """
    import numpy as np
    from scipy.optimize import minimize
    from math import comb
    if not limit:return [],{"generator":"heat_control"}
    state=ns.initial(w)
    support=optimized_support(w,limit,check)
    if not support:return None,{"generator":"unsupported_or_empty_odd_support"}
    W=sorted(support+[tuple(-i for i in k) for k in support])
    K=np.asarray(W,dtype=float);k2=(K*K).sum(axis=1)
    index={k:i for i,k in enumerate(W)}
    output=sorted(set(W)|{tuple(a+b for a,b in zip(p,q)) for p in W for q in W if any(a+b for a,b in zip(p,q))})
    out_index={k:i for i,k in enumerate(output)}
    O=np.asarray(output,dtype=float);o2=(O*O).sum(axis=1)
    wi=np.asarray([out_index[k] for k in W],dtype=int)
    pairs=[(i,j,out_index[s]) for i,p in enumerate(W) for j,q in enumerate(W)
           if any(s:=tuple(a+b for a,b in zip(p,q)))]
    ip,iq,io=np.asarray(pairs,dtype=int).T
    Q=K[iq]
    pos=np.asarray([index[k] for k in support],dtype=int)
    neg=np.asarray([index[tuple(-j for j in k)] for k in support],dtype=int)
    basis=np.zeros((len(support),2,3))
    for i,k in enumerate(support):
        pivot=max(range(3),key=lambda j:abs(k[j]))
        for n,j in enumerate(j for j in range(3) if j!=pivot):
            basis[i,n,j]=1
            basis[i,n,pivot]=-k[j]/k[pivot]
    amplitudes=np.asarray([[float(v) for v in state.get((k,1),ns.ZERO)] for k in W])
    amp=float(np.max(np.abs(amplitudes)))
    scale=max(1e-8,min(amp,amp*amp))
    size=degree*len(support)*2
    train=np.asarray(sorted(set([j/24 for j in range(25)]+[1-2**(-j) for j in range(2,9)])))
    holdout=(train[1:]+train[:-1])/2
    def build(z):
        d=1+c*(1-z)
        r=(1+c)*(1-z)/d;rp=-(1+c)/(d*d)
        phi=[];dphi=[]
        for j in range(1,degree+1):
            h=degree-j;factor=comb(degree,j)
            phi.append(factor*r**j*(1-r)**h)
            dp=j*r**(j-1)*(1-r)**h
            if h:dp-=h*r**j*(1-r)**(h-1)
            dphi.append(factor*dp*rp)
        phi=np.asarray(phi).T;dphi=np.asarray(dphi).T
        linear=phi[:,:,None]*(1-k2)[None,None,:]+z[:,None,None]*dphi[:,:,None]/2
        heat=z[:,None,None]**(2*k2[None,:,None]-2)*amplitudes[None,:,:]
        weight=o2[None,:,None]/len(z)
        z2=z[:,None,None]**2
        def evaluate(flat,gradient=True):
            check()
            coords=flat.reshape(degree,len(support),2)*scale
            vec=np.einsum("jpi,pic->jpc",coords,basis)
            C=np.zeros((degree,len(W),3))
            C[:,pos,:]=vec;C[:,neg,:]=-vec
            v=heat+np.einsum("tj,jkc->tkc",phi,C)
            left=v[:,ip,:];right=v[:,iq,:]
            fac=np.einsum("tpc,pc->tp",left,Q)
            nl=np.zeros((len(z),len(output),3))
            np.add.at(nl,(slice(None),io,slice(None)),fac[:,:,None]*right)
            nl-=np.sum(nl*O[None,:,:],axis=2)[:,:,None]*O[None,:,:]/o2[None,:,None]
            # For odd fields the imaginary coefficient of B(v,v) has + sign.
            residual=z2*nl
            residual[:,wi,:]+=np.einsum("tjk,jkc->tkc",linear,C)
            loss=float(np.sum(weight*residual**2))
            if not gradient:return loss
            g=2*weight*residual
            gn=g*z2
            gn-=np.sum(gn*O[None,:,:],axis=2)[:,:,None]*O[None,:,:]/o2[None,:,None]
            go=gn[:,io,:]
            gv=np.zeros_like(v)
            np.add.at(gv,(slice(None),ip,slice(None)),np.sum(go*right,axis=2)[:,:,None]*Q[None,:,:])
            np.add.at(gv,(slice(None),iq,slice(None)),fac[:,:,None]*go)
            gc=np.einsum("tj,tkc->jkc",phi,gv)+np.einsum("tjk,tkc->jkc",linear,g[:,wi,:])
            grad=scale*np.einsum("jpc,pic->jpi",gc[:,pos,:]-gc[:,neg,:],basis)
            return loss,grad.ravel()
        return evaluate
    objective=build(train);validate=build(holdout)
    zero=np.zeros(size)
    loss0,grad0=objective(zero);hold0=validate(zero,False)
    denom=max(loss0,1e-30)
    # Directional derivative check catches sign/adjoint errors in the generator.
    direction=np.sin(np.arange(1,size+1,dtype=float));direction/=np.linalg.norm(direction)
    eps=1e-6
    fd=(objective(eps*direction,False)-objective(-eps*direction,False))/(2*eps)
    analytic=float(grad0@direction)
    grad_error=abs(fd-analytic)/max(abs(fd),abs(analytic),denom,1e-30)
    if not np.isfinite(grad_error) or grad_error>1e-4:
        raise ArithmeticError("global residual optimizer gradient check")
    def cost(x):
        loss,grad=objective(x)
        return loss/denom,grad/denom
    result=minimize(cost,zero,jac=True,method="L-BFGS-B",
                    bounds=[(-16,16)]*size,
                    options={"maxiter":100,"maxfun":180,"ftol":1e-11,"gtol":1e-8})
    check()
    flat=result.x
    if not np.all(np.isfinite(flat)):raise ArithmeticError("nonfinite optimizer")
    # Quantize free transverse coordinates. The exact reconstruction computes
    # the pivot coefficient rationally and enforces conjugacy.
    rounded=np.rint(flat.reshape(degree,len(support),2)*scale*OPTIMIZED_GRID).astype(np.int64)
    serialized=[{"k":list(k),"values":rounded[:,i,:].tolist()} for i,k in enumerate(support)]
    quantized=rounded.astype(float).ravel()/(scale*OPTIMIZED_GRID)
    loss=objective(quantized,False);held=validate(quantized,False)
    if not np.isfinite(loss) or not np.isfinite(held):
        raise ArithmeticError("nonfinite quantized objective")
    return serialized,{"generator":"global_collocation_lbfgsb","train_nodes":len(train),
                       "heldout_nodes":len(holdout),"positive_modes":len(support),
                       "residual_wavevectors":len(output),"iterations":int(result.nit),
                       "objective_calls":int(result.nfev),"converged":bool(result.success),
                       "initial_sampled_rms":float(np.sqrt(loss0)),
                       "optimized_sampled_rms":float(np.sqrt(loss)),
                       "initial_heldout_rms":float(np.sqrt(hold0)),
                       "optimized_heldout_rms":float(np.sqrt(held)),
                       "gradient_check_relative_error":float(grad_error)}

def optimized_barrier_search(g,f,D,check):
    gp,fp=bernstein_power(g),bernstein_power(f)
    D2=poly_mul(D,D)
    zs=(F(0),F(1,4),F(1,2),F(3,4),F(7,8),F(15,16),F(63,64),F(1))
    vals=[(z,poly_eval(gp,z)/poly_eval(D,z),poly_eval(fp,z)/poly_eval(D2,z)) for z in zs]
    tested=passed=0;best=None
    for a,bc,r in RATIONAL_SHAPES:
        check();K0,E,pmax=rational_shape(a,bc,r)
        der=poly_add(poly_mul([F(1-i)*v for i,v in enumerate(K0)],E),
                     [F(0)]+poly_mul(K0,poly_derivative(E)))
        base=[]
        for z,G,F0 in vals:
            e=poly_eval(E,z);k=poly_eval(K0,z)
            base.append((poly_eval(der,z)/(2*e*e)-z*z*G*k/e,z*(k/e)**2,z*F0))
        for q in CONTINUOUS_AMPS:
            for N in TRIAD_SPLITS:
                check();B,C=triad_constants(N)
                if B*q*pmax>=1:continue
                tested+=1
                minimum=min(q*v-(B+C)*q*q*s-rhs for v,s,rhs in base)
                if best is None or minimum>best:best=minimum
                if minimum<0:continue
                passed+=1
                for elevation in CONTINUOUS_ELEVATIONS:
                    row=rational_certificate_row(g,f,D,q,a,bc,r,N,elevation)
                    if row is not None:
                        return row,{"tested":tested,"sample_pass":passed,"margin_lower":row["margin_lower"]}
    return None,{"tested":tested,"sample_pass":passed,"best_sample_minimum":str(best) if best is not None else None}

def optimized_search(task,w,check):
    attempts=[]
    try:
        for degree,limit,c in OPTIMIZED_POLICIES:
            check()
            try:
                coeff,metrics=optimized_candidate(w,degree,limit,c,check)
                if coeff is None:
                    attempts.append(dict(metrics,degree=degree,mode_limit=limit,denominator_scale=c))
                    continue
                P,D,R=optimized_recipe(w,degree,limit,c,coeff,check)
            except ns.WorkLimit:
                attempts.append({'degree':degree,'mode_limit':limit,'denominator_scale':c,'status':'FOURIER_WORK_LIMIT'})
                continue
            except ArithmeticError as exc:
                attempts.append({'degree':degree,'mode_limit':limit,'denominator_scale':c,'status':'CANDIDATE_REJECTED','reason':str(exc)})
                continue
            D2=poly_mul(D,D)
            g,f=compact_envelopes(P,R,"strain",check)
            fp=bernstein_power(f)
            metrics.update({"degree":degree,"mode_limit":limit,"denominator_scale":c,
                            "reference_terms":len(P),"full_residual_terms":len(R),
                            "certified_F_over_z2_upper":str(t61.up(positive_ratio_upper(fp,D2,64))),
                            "certified_F_upper":str(t61.up(positive_ratio_upper([F(0),F(0)]+fp,D2,64))),
                            "initial_F_upper":str(f[-1])})
            for mode in ("strain","signed"):
                check()
                if mode=="signed":g,f=compact_envelopes(P,R,mode,check)
                proof,report=optimized_barrier_search(g,f,D,check)
                attempts.append(dict(metrics,**report,envelope=mode,
                                     status="PASS" if proof is not None else "NO_GLOBAL_BARRIER"))
                if proof is not None:
                    return {"method":OPTIMIZED_VERSION,"task_sha256":t61.digest(task),
                            "degree":degree,"mode_limit":limit,"denominator_scale":c,
                            "coefficients":coeff,"envelope":mode,"proof":proof},attempts
    except TimeoutError:
        attempts.append({"status":"DEADLINE"})
    except ns.WorkLimit:
        attempts.append({"status":"FOURIER_WORK_LIMIT"})
    return None,attempts
