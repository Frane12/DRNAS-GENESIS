"""Exact independent process verifier. Does not import SciPy/SymPy or run search."""
from fractions import Fraction as Q
from structure_domain import task,project
from physics_structure import verify as check_combination
from nhc import digest

def verify(t,c):
    try:
        c=project(t,c)
        if c['task_sha256']!=digest(t):return False
        rows,mode,names=task(t)
        if c['status']=='AFFINE_FEASIBLE_MODEL':
            pt={k:Q(v) for k,v in c['point'].items()}
            for r in rows:
                x=sum((Q(v)*pt[k] for k,v in r['a'].items()),Q(0));b=Q(r['b'])
                if r['sense']=='=' and x!=b or r['sense']=='<=' and x>b:return False
            return True
        proof={k:v for k,v in c.items() if k not in ('task_sha256','status')}
        proof['kind']='contradiction' if c['status']=='AFFINE_INCONSISTENT' else 'identity'
        return check_combination(rows,proof)
    except (ValueError,KeyError,TypeError,ArithmeticError,RecursionError):return False
