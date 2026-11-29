"""SymPy generator: exact linear kernels for symmetry search and inverse action synthesis."""
import argparse,json
import sympy as S
from gauge_domain import parse
from nhc import digest,strict_json

def coords(n):return S.symbols('u v ut vt ux vx') if n==2 else S.symbols('u v A B ut vt At Bt ux vx Ax Bx')
def expr(p,z):return sum((S.Rational(v.numerator,v.denominator)*S.prod(x**k for x,k in zip(z,e)) for e,v in p.items()),S.S(0))
def out(L,z):return [[str(v),list(e)] for e,v in S.Poly(L,*z).terms() if v]
def transformations(n,z,g):
    if n==2:
        M=S.Matrix(g);return [S.Matrix.vstack(*(M*S.Matrix(z[i:i+2]) for i in (0,2,4)))]
    u,v,A,B,ut,vt,At,Bt,ux,vx,Ax,Bx=z
    return [S.Matrix(a) for a in [(-v,u,0,0,-vt,ut,0,0,-vx,ux,0,0),(0,0,1,0,-v,u,0,0,0,0,0,0),(0,0,0,1,0,0,0,0,-v,u,0,0),(0,0,0,0,0,0,1,0,0,0,0,0),(0,0,0,0,0,0,0,1,0,0,1,0),(0,0,0,0,0,0,0,0,0,0,0,1)]]
def variation(L,z,tr):return [S.Poly(sum(S.diff(L,x)*d for x,d in zip(z,row)),*z).as_dict() for row in tr]
def linear_matrix(columns):
    flat=[{(i,e):v for i,d in enumerate(col) for e,v in d.items()} for col in columns];keys=sorted(set().union(*(set(c) for c in flat)))
    return S.Matrix([[col.get(k,0) for col in flat] for k in keys]) if keys else S.zeros(0,len(columns))
def certificate(t,L,g,z):
    n=len(z)//3;r={'task_sha256':digest(t),'status':'VARIATIONAL_SYMMETRY_CERTIFIED','lagrangian':out(L,z),'generator':[[str(v) for v in row] for row in g] if g is not None else []}
    if n==2:
        Q=S.Matrix(g)*S.Matrix(z[:2]);r['current']=[out(sum(S.diff(L,z[h*2+i])*Q[i] for i in range(2)),z) for h in (1,2)]
    return r

def search(t,method='full',budget=2000):
    n,L,g,basis,anchors=parse(t);z=coords(n);mode=t['mode']
    if L is not None:L=expr(L,z)
    if mode=='discover':
        choices=[[[0,-1],[1,0]],[[1,0],[0,-1]]]
        if method=='restricted':
            for m in choices:
                if not any(variation(L,z,transformations(n,z,m))):return certificate(t,L,m,z)
            return None
        if budget<4:return None
        mats=[[[int(2*i+j==k) for j in range(2)] for i in range(2)] for k in range(4)]
        M=linear_matrix([variation(L,z,transformations(n,z,m)) for m in mats]);ns=M.nullspace()
        if not ns:return None
        q=ns[0];return certificate(t,L,[[q[0],q[1]],[q[2],q[3]]],z)
    tr=transformations(n,z,g)
    if mode=='check':return certificate(t,L,g,z) if not any(variation(L,z,tr)) else None
    ids=[i for i,e in enumerate(basis) if method=='full' or sum(e)<=2]
    if any(v and i not in ids for i,v in anchors.items()) or not ids or len(ids)>budget:return None
    mon=[S.prod(x**k for x,k in zip(z,basis[i])) for i in ids]
    M=linear_matrix([variation(m,z,tr) for m in mon]);rhs=S.zeros(M.rows,1)
    for i,v in anchors.items():
        if i in ids:M=M.col_join(S.Matrix([[int(j==i) for j in ids]]));rhs=rhs.col_join(S.Matrix([S.Rational(v.numerator,v.denominator)]))
    try:sol,params=M.gauss_jordan_solve(rhs)
    except ValueError:return None
    sol=sol.subs({p:0 for p in params});L=S.expand(sum(a*b for a,b in zip(sol,mon)))
    return certificate(t,L,g,z)

def main():
    p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--method',choices=('restricted','full'),default='full');p.add_argument('--budget',type=int,default=2000);p.add_argument('--seconds',type=float,default=20);a=p.parse_args()
    try:print(json.dumps(search(strict_json(open(a.task,'rb').read()),a.method,a.budget) or {}))
    except (ValueError,TypeError,KeyError,ArithmeticError):print('{}')
if __name__=='__main__':main()
