"""Opt-in NS60: vector Abel majorants and bounded third Duhamel correction.
All arithmetic is rational; the final defect includes every generated mode.
"""
from collections import defaultdict
from fractions import Fraction as F
from math import ceil, isqrt
from . import ns_fourier as ns

VERSION = '1.1-experimental'
PPM = 1_000_000
SCALE = 10**12
PAIR_LIMIT = 1_000_000
FIRST = tuple(map(F, ('1/2', '3/4', '1', '5/4')))
SECOND = tuple((F(a), F(b)) for a,b in ((1,'1/4'),(1,'1/2'),(1,'3/4'),(1,1),(1,'5/4'),('3/4','3/4')))
THIRD = (('cc',F(1,4)),('cc',F(1)),('full',F(1)))


def sqrt_upper(x):
    x = F(x)
    if x < 0:
        raise ValueError('negative square')
    n, d = x.numerator*SCALE*SCALE, x.denominator
    k = isqrt(n//d)
    return F(k + (k*k*d < n), SCALE)


def envelope(field, weighted, check=lambda: None):
    """Vector Abel sum: prefix norms in R^6 (real and imaginary parts)."""
    groups = defaultdict(lambda: defaultdict(lambda: [F(0)]*6))
    for (k, rate, power, phase), vec in field.items():
        for i, value in enumerate(vec):
            groups[k,power][rate][i+3*phase] += value
    out = defaultdict(F)
    for (k,power), rates in groups.items():
        check()
        weight = ns.inverse_wave_bound(k) if weighted else 1
        prefix, previous = [F(0)]*6, F(0)
        for rate, vec in sorted(rates.items()):
            prefix = [x+y for x,y in zip(prefix,vec)]
            current = sqrt_upper(sum(x*x for x in prefix))*weight
            out[rate,power] += current-previous
            previous = current
    return {k:v for k,v in out.items() if v}


def majorants(reference, residual, check=lambda: None):
    a, f = envelope(reference,False,check), envelope(residual,True,check)
    if len(a)**2 > PAIR_LIMIT:
        raise ns.WorkLimit('NS60 envelope budget')
    b = sum((x*ns.moment(m,h) for (m,h),x in f.items()), F(0))
    j = F(0)
    for (m,h),x in a.items():
        check()
        j += sum((x*y*ns.moment(m+n,h+g) for (n,g),y in a.items()), F(0))
    if b < 0 or j < 0:
        raise ArithmeticError('negative envelope integral')
    return F(ceil(b*SCALE),SCALE), F(ceil(j*SCALE),SCALE)


def nonlinear(left, right, check=lambda: None):
    """Bounded, exhaustive products. Split into blocks, never drop a mode."""
    if len(left)*len(right) > PAIR_LIMIT:
        raise ns.WorkLimit('NS60 pair budget')
    if not left or not right:
        return {}
    block = ns.MAX_PAIR_PRODUCTS//len(right)
    if block < 1:
        raise ns.WorkLimit('NS60 right field budget')
    items = list(left.items())
    parts = []
    for i in range(0,len(items),block):
        check()
        parts.append((1,ns.nonlinear(dict(items[i:i+block]),right,check)))
    return ns.combine(*parts)


def direct_defect(ref, check=lambda: None):
    return ns.combine((1,nonlinear(ref,ref,check)),(-1,ns.heat(ref)))


def recipe(w,a,b,g,variant,check=lambda: None):
    c,d,e = {},{},{}
    if a:
        c = ns.duhamel(nonlinear(w,w,check))
    if b:
        d = ns.duhamel(ns.combine((1,nonlinear(w,c,check)),(1,nonlinear(c,w,check))))
    if g:
        forcing = nonlinear(c,c,check)
        if variant == 'full':
            forcing = ns.combine((1,forcing),(1,nonlinear(w,d,check)),(1,nonlinear(d,w,check)))
        e = ns.duhamel(forcing)
    return ns.combine((1,w),(a,c),(b,d),(g,e))


def valid_recipe(a,b,g,variant):
    if variant == 'none' and g == 0:
        return (a==b==0) or (b==0 and a in FIRST) or (a,b) in SECOND
    return a==b==1 and (variant,g) in THIRD


def verify(task, cert):
    """Rebuild the reference and independently evaluate C(W,W)-HW."""
    try:
        _,order,w = ns.parse(task)
        if order!=3 or cert['status']!=ns.CERTIFICATE_CLAIM or cert['majorant']!='vector_abel':
            return False
        a,b,g,q = (ns.rational(cert[k]) for k in ('alpha','beta','gamma','cap'))
        variant = cert['third_variant']
        if q not in ns.CAPS or not valid_recipe(a,b,g,variant):
            return False
        ref = recipe(w,a,b,g,variant)
        if ns.initial(ref)!=ns.initial(w) or any(ns.dot(k,v) for (k,_,_,_),v in ref.items()):
            return False
        bound = ns.ratio_bound(*majorants(ref,direct_defect(ref)),q)
        return bound is not None and bound<1 and type(cert['ratio_upper_ppm']) is int and ceil(PPM*bound)==cert['ratio_upper_ppm']
    except (ValueError,KeyError,TypeError,ArithmeticError):
        return False


def search(task, task_sha, check):
    viscosity,order,w = ns.parse(task)
    ww = nonlinear(w,w,check)
    report = {'version':VERSION,'diagnostics':ns.diagnostics(w,ww,viscosity),'orders':{},'majorant':'vector_abel','third_skipped_after_pass':False}
    axis = ns.planar_axis(w)
    if axis is not None:
        return {'task_sha256':task_sha,'status':ns.PLANAR_CLAIM,'axis':axis},report
    best = None

    def consider(order,a,b,g,variant,ref,res):
        nonlocal best
        check()
        if len(ref)**2>PAIR_LIMIT:
            raise ns.WorkLimit('audit pair budget')
        B,J = majorants(ref,res,check)
        scores=[]
        for q in ns.CAPS:
            check()
            value=ns.ratio_bound(B,J,q)
            if value is not None:scores.append((value,q))
        row=report['orders'].setdefault(str(order),{'evaluated':0,'passing':0})
        row['evaluated']+=1
        if not scores:return
        value,q=min(scores)
        upper=ceil(PPM*value)
        if upper.bit_length()<=512:
            row['best_upper_ppm']=min(upper,row.get('best_upper_ppm',upper))
        if value<1:
            row['passing']+=1
            if best is None or value<best[0]:
                best=(value,{'task_sha256':task_sha,'status':ns.CERTIFICATE_CLAIM,'alpha':str(a),'beta':str(b),'gamma':str(g),'third_variant':variant,'majorant':'vector_abel','cap':str(q),'ratio_upper_ppm':upper})

    try:
        consider(0,0,0,0,'none',w,ww)
        c=ns.duhamel(ww)
        wc=ns.combine((1,nonlinear(w,c,check)),(1,nonlinear(c,w,check)))
        cc=nonlinear(c,c,check)
        for a in FIRST:
            consider(1,a,0,0,'none',ns.combine((1,w),(a,c)),ns.combine((1-a,ww),(a,wc),(a*a,cc)))
        d=ns.duhamel(wc)
        wd=ns.combine((1,nonlinear(w,d,check)),(1,nonlinear(d,w,check)))
        cd=ns.combine((1,nonlinear(c,d,check)),(1,nonlinear(d,c,check)))
        dd=nonlinear(d,d,check)
        for a,b in SECOND:
            ref=ns.combine((1,w),(a,c),(b,d))
            res=ns.combine((1-a,ww),(a-b,wc),(a*a,cc),(b,wd),(a*b,cd),(b*b,dd))
            consider(2,a,b,0,'none',ref,res)
        if best is None:
            for variant,g in THIRD:
                try:
                    e=ns.duhamel(cc if variant=='cc' else ns.combine((1,cc),(1,wd)))
                    ref=ns.combine((1,w),(1,c),(1,d),(g,e))
                    consider(3,1,1,g,variant,ref,direct_defect(ref,check))
                except ns.WorkLimit:
                    report['search_limited']='FOURIER_WORK_LIMIT'
                if best is not None:break
        else:
            report['third_skipped_after_pass']=True
    except TimeoutError:
        report['search_limited']='DEADLINE'
    except ns.WorkLimit:
        report['search_limited']='FOURIER_WORK_LIMIT'
    return (best[1] if best is not None else None),report
