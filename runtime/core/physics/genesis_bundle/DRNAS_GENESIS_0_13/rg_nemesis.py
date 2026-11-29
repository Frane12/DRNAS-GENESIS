"""Bounded exact witness search for a requested AF or inverse-coupling window bound."""
from time import monotonic
from rg_domain import parse
from audit_rg import coefficients
from audit_spectrum import residual
from nhc import digest

def challenge(t,seconds=1,budget=4096):
    deadline=monotonic()+seconds;count=0
    try:
        rows,h,n,a,end,floor=parse(t)
        if any(residual(t['spectrum_task'],rows).values()):return None,'INVALID_TASK',0
        if t['require']=='analysis':return None,'NOT_REQUESTED',0
        b=coefficients(rows,h,n)
        # Try endpoint obstruction first; alternative valid witness to generator order.
        for k in ('WINDOW','AF'):
            if t['require'] not in (k.lower(),'both'):continue
            for j in range(3):
                if count>=budget or monotonic()>=deadline:return None,'BUDGET_EXHAUSTED',count
                count+=1;value=a[j]-b[j]*end if k=='WINDOW' else b[j]
                if (k=='WINDOW' and value<floor) or (k=='AF' and j>0 and value>=0):
                    return {'task_sha256':digest(t),'status':'RG_REQUIREMENT_REFUTED','group':j,'criterion':k,'value':str(value)},'WITNESS_CANDIDATE',count
        return None,'NO_WITNESS',count
    except (ValueError,TypeError,KeyError,ArithmeticError):return None,'INVALID_TASK',count
