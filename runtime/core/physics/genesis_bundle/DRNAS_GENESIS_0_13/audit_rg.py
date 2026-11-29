"""Independent coefficient calculation by integer index sums, no rg_engine import."""
from collections import Counter
from fractions import Fraction as F
from rg_domain import parse
from audit_spectrum import residual
from nhc import digest,canonical

# (dimension, twice weak index including color, twice color index including weak)
IND={'s':(1,0,0),'l':(2,1,0),'c':(3,0,1),'cb':(3,0,1),'q':(6,3,2),'qb':(6,3,2)}

def coefficients(rows,h,n):
    counts=Counter(rows);s0=s1=s2=0
    for (r,z),count in counts.items():
        d,i2,i3=IND[r];s0+=count*d*z*z;s1+=count*i2;s2+=count*i3
    # common-denominator independent form, including Higgs.
    return [F(n*s0+h*h,6*h*h),F(2*n*s1-43,6),F(n*s2-33,3)]

def verify(t,c):
    if c['task_sha256']!=digest(t):return False
    rows,h,n,a,end,floor=parse(t)
    if any(residual(t['spectrum_task'],rows).values()):return False
    b=coefficients(rows,h,n);v=[x-end*y for x,y in zip(a,b)]
    af=[y<0 for y in b];ok=[x>=floor for x in v]
    require=t['require']
    if c['status']=='RG_REQUIREMENT_REFUTED':
        j=c['group'];k=c['criterion']
        if j not in (0,1,2):return False
        if k=='AF':return require in ('af','both') and j in (1,2) and b[j]>=0 and F(c['value'])==b[j]
        if k=='WINDOW':return require in ('window','both') and v[j]<floor and F(c['value'])==v[j]
        return False
    if require in ('af','both') and not all(af[1:]):return False
    if require in ('window','both') and not all(ok):return False
    expected={'task_sha256':digest(t),'status':'RG_ONE_LOOP_CERTIFIED','betas':list(map(str,b)), 'inverse_end_formal':list(map(str,v)), 'asymptotically_free':af,'window_ok':ok,
        'floor_tau':[str((x-floor)/y) if y>0 else None for x,y in zip(a,b)],'landau_tau':[str(x/y) if y>0 else None for x,y in zip(a,b)]}
    return canonical(c)==canonical(expected)
