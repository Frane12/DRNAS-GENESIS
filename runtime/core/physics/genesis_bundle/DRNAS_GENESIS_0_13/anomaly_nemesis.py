"""Independent witness search: evaluate explicit charge sums, not generator."""
from anomaly_domain import parse
from nhc import digest
import time

def challenge(t,seconds=1,budget=4096):
    stop=time.monotonic()+seconds
    try:
        names,cs,z=parse(t)
        if z is None:return None,'NOT_SUPPORTED',0
        q,u,d,l,e,*tail=z;h=tail[-1];n=tail[0] if len(tail)==2 else 0
        vals={'su3_mixed':2*q+u+d,'su2_mixed':3*q+l,'gravity_mixed':6*q+3*u+3*d+2*l+e+n,
              'abelian_cubic':6*q**3+3*u**3+3*d**3+2*l**3+e**3+n**3,
              'up':q+u+h,'down':q+d-h,'lepton':l+e-h,'dirac':l+n+h,'majorana':2*n}
        count=0
        for k in ('su3_mixed','su2_mixed','gravity_mixed','abelian_cubic',*cs):
            if time.monotonic()>=stop or count>=budget:return None,'BUDGET_EXHAUSTED',count
            count+=1
            if vals[k]:return {'task_sha256':digest(t),'status':'CHARGE_ASSIGNMENT_REFUTED','witness':[k,str(vals[k])]},'WITNESS_CANDIDATE',count
        return None,'NO_WITNESS',count
    except (ValueError,TypeError,KeyError,ArithmeticError):return None,'INVALID_TASK',0
