"""Synthesize exact linear kernel and residual cubic, without known SM charges."""
import argparse,json
from sympy import Matrix, symbols, Poly, expand, factor_list
from anomaly_domain import parse,req
from nhc import digest,strict_json

def equations(names,cs):
    rows={
      'su3_mixed':{'Q':2,'Uc':1,'Dc':1}, 'su2_mixed':{'Q':3,'L':1},
      'gravity_mixed':{'Q':6,'Uc':3,'Dc':3,'L':2,'Ec':1,'Nc':1},
      'up':{'Q':1,'Uc':1,'H':1},'down':{'Q':1,'Dc':1,'H':-1},
      'lepton':{'L':1,'Ec':1,'H':-1},'dirac':{'L':1,'Nc':1,'H':1},'majorana':{'Nc':2}}
    return [(k,[rows[k].get(n,0) for n in names]) for k in ('su3_mixed','su2_mixed','gravity_mixed',*cs)]

def generate(t,budget=2000):
    names,cs,z=parse(t);n=len(names);eq=equations(names,cs);base={'task_sha256':digest(t)}
    if budget<n*len(eq):return None
    weights=[{'Q':6,'Uc':3,'Dc':3,'L':2,'Ec':1,'Nc':1,'H':0}[x] for x in names]
    if z is not None:
        values=[(k,sum(a*b for a,b in zip(r,z))) for k,r in eq]+[('abelian_cubic',sum(w*b**3 for w,b in zip(weights,z)))]
        for k,v in values:
            if v:return {**base,'status':'CHARGE_ASSIGNMENT_REFUTED','witness':[k,str(v)]}
        return {**base,'status':'CHARGE_ASSIGNMENT_CERTIFIED'}
    A=Matrix([r for k,r in eq]);_,piv=A.rref();free=[i for i in range(n) if i not in piv];basis=A.nullspace();d=len(basis)
    factors=[]
    if d:
        p=symbols('p0:'+str(d));x=Matrix.hstack(*basis)*Matrix(p)
        cubic=Poly(expand(sum(w*v**3 for w,v in zip(weights,x))),*p)
        terms=[[str(v),list(e)] for e,v in sorted(cubic.terms()) if v]
        if terms:
            scale,fs=factor_list(cubic.as_expr(),*p)
            if all(Poly(f,*p).total_degree()==1 and Poly(f,*p).TC()==0 for f,_ in fs):
                factors=[str(scale),[ [str(Poly(f,*p).coeff_monomial(x)) for x in p] for f,m in fs for _ in range(m) ]]
    else:terms=[]
    return {**base,'status':'CHARGE_FAMILY_CERTIFIED','free_columns':free,'basis':[list(map(str,b)) for b in basis],'cubic':terms,'factorization':factors}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--seconds',type=float,default=20);p.add_argument('--budget',type=int,default=2000);a=p.parse_args()
    try:
        with open(a.task,'rb') as f:t=strict_json(f.read())
        print(json.dumps(generate(t,a.budget) or {'status':'UNKNOWN'}))
    except (ValueError,TypeError,KeyError,ArithmeticError):print('{"status":"UNKNOWN"}')
