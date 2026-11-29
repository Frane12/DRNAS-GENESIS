"""Exact independent corner witnesses against negative SU2 reduced beta."""
from itertools import product
from time import monotonic
from fractions import Fraction as F
from rg2_domain import parse
from audit_rg2 import coefficients
from audit_spectrum import residual
from nhc import digest

def challenge(t,seconds=1,budget=4096):
    if t.get('require')!='negative_su2':return None,'NOT_REQUESTED',0
    try:
        rows,h,n,eps,pairs=parse(t)
        if any(residual(t['spectrum_task'],rows).values()):return None,'INVALID_TASK',0
        b,B,D=coefficients(rows,h,n,pairs);stop=monotonic()+seconds;count=0
        for p in product((F(0),eps),repeat=2+len(D)):
            if monotonic()>=stop or count>=budget:return None,'BUDGET_EXHAUSTED',count
            x=[p[0],eps,p[1]];z=p[2:];count+=1
            v=b[1]+sum(a*c for a,c in zip(B[1],x))-sum(d[1]*c for d,c in zip(D,z))
            if v>=0:return {'task_sha256':digest(t),'status':'RG2_SIGN_REFUTED','x':list(map(str,x)),'z':list(map(str,z)),'value':str(v)},'WITNESS_CANDIDATE',count
        return None,'NO_WITNESS',count
    except (ValueError,TypeError,KeyError,ArithmeticError):return None,'INVALID_TASK',0
