"""Try to defeat an inconsistency hypothesis with an exact feasible point."""
import time
from fractions import Fraction as Q
from nhc import digest
from structure_domain import task
from audit_structure import verify

def challenge(t,seconds=1,budget=4096):
    start=time.monotonic();n=0
    try:
        rows,mode,names=task(t)
        if mode!='contradiction':return None,'NOT_APPLICABLE',0
        def check(v):
            c={'status':'AFFINE_FEASIBLE_MODEL','task_sha256':digest(t),'point':dict(zip(names,map(str,v)))}
            return c if verify(t,c) else None
        c=check([0]*len(names));n+=1
        if c:return c,'WITNESS_CANDIDATE',n
        if not names or time.monotonic()-start>=seconds or n>=budget:return None,'NO_WITNESS_FOUND',n
        from scipy.optimize import linprog
        rem=seconds-(time.monotonic()-start)
        if rem<=0:return None,'BUDGET_EXHAUSTED',n
        def group(s):
            a=[[float(Q(r['a'].get(k,'0'))) for k in names] for r in rows if r['sense']==s]
            b=[float(Q(r['b'])) for r in rows if r['sense']==s];return a or None,b or None
        au,bu=group('<=');ae,be=group('=')
        sol=linprog([0]*len(names),A_ub=au,b_ub=bu,A_eq=ae,b_eq=be,bounds=[(None,None)]*len(names),method='highs',options={'time_limit':max(.001,rem)})
        if sol.success:
            for d in (1000,1000000,1000000000):
                if n>=budget or time.monotonic()-start>=seconds:break
                c=check([Q(float(x)).limit_denominator(d) for x in sol.x]);n+=1
                if c:return c,'WITNESS_CANDIDATE',n
        return None,'NO_WITNESS_FOUND',n
    except (ValueError,TypeError,KeyError,ArithmeticError,ImportError,RuntimeError):return None,'INVALID_OR_UNSUPPORTED',n
