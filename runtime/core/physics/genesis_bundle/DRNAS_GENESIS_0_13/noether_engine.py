"""Generator: canonical symmetry templates and exact joint kernel search.
The verifier computes all coefficients independently using Fraction arithmetic.
"""
import argparse,itertools,json
import sympy as S
from sympy.polys.matrices import DomainMatrix
from noether_domain import parse,parse_candidate
from nhc import digest,strict_json
V=S.symbols('t x u p q a b c');t0,x,u,p,q,a,b,c=V;W=V[:5]
METHODS=('shift','translations','kernel')
def expr(poly):return sum((S.Rational(v.numerator,v.denominator)*S.prod(y**k for y,k in zip(W,e)) for e,v in poly.items()),S.S(0))
def out(z):return [[str(co),list(e)] for e,co in S.Poly(z,*W).terms() if co]
def total(z,axis):
    ids=(p,a,b) if axis==0 else (q,b,c)
    return S.diff(z,V[axis])+sum(S.diff(z,y)*v for y,v in zip((u,p,q),ids))
def cert(t,Q,Jt,Jx,status='NOETHER_IDENTITY_CERTIFIED',w=None):
    r={'task_sha256':digest(t),'status':status,'candidate':{'Q':out(Q),'Jt':out(Jt),'Jx':out(Jx)}}
    if w is not None:r['witness']=w
    return r

def powers(degree):
    for k in range(degree+1):
        for indices in itertools.combinations_with_replacement(range(5),k):
            yield S.prod(W[i] for i in indices)
def search(t,method='kernel',budget=2000):
    L,requested_q,requested=parse(t);L=expr(L);P=S.diff(L,p);X=S.diff(L,q)
    E=S.expand(S.diff(L,u)-total(P,0)-total(X,1));d=t['current_degree']
    if not E:return None
    def resid(Q,Jt,Jx):return S.Poly(Q*E+total(Jt,0)+total(Jx,1),*V)
    def valid(Q,Jt,Jx):
        if Q==0 or not resid(Q,Jt,Jx).is_zero:return None
        r=cert(t,Q,Jt,Jx);parse_candidate(r['candidate'],d);return r
    if requested is not None:
        Q,Jt,Jx=map(expr,requested);r=resid(Q,Jt,Jx)
        if r.is_zero:return cert(t,Q,Jt,Jx)
        i,v=r.terms()[0];return cert(t,Q,Jt,Jx,'NOETHER_IDENTITY_REFUTED',{'index':list(i),'value':str(v)})
    wanted=expr(requested_q) if requested_q is not None else None
    if method in ('shift','translations'):
        choices=[(S.S(1),0,0)] if method=='shift' else [(p,1,0),(q,0,1)]
        for Q,ct,cx in choices:
            if wanted is not None:
                # Scalar multiples of these symmetries are allowed.
                m=S.cancel(wanted/Q)
                if not m.is_Rational or m==0:continue
                Q=wanted;ct*=m;cx*=m
            try:
                r=valid(Q,P*Q-ct*L,X*Q-cx*L)
                if r:return r
            except ValueError:continue
        return None
    if method!='kernel':return None
    # Direct off-shell divergence identity with coefficients of Q and J unknown.
    # Columns are Q_i*E, D_t J_i, D_x J_i. Ignore gauge/trivial currents Q=0.
    qb=[wanted] if wanted is not None else list(powers(2));jb=list(powers(d))
    if len(qb)+2*len(jb)>budget:return None
    cols=[S.Poly(z*E,*V).as_dict() for z in qb]+[S.Poly(total(z,i),*V).as_dict() for i in (0,1) for z in jb]
    keys=sorted(set().union(*(set(col) for col in cols)));idx={e:i for i,e in enumerate(keys)}
    M=S.MutableSparseMatrix(len(keys),len(cols),{(idx[e],j):v for j,col in enumerate(cols) for e,v in col.items() if v})
    ns=DomainMatrix.from_Matrix(M).to_field().nullspace().to_Matrix()
    for row in ns.tolist():
        k=len(qb);m=len(jb);Q=S.expand(sum(v*z for v,z in zip(row[:k],qb)))
        if not Q:continue
        Jt=S.expand(sum(v*z for v,z in zip(row[k:k+m],jb)));Jx=S.expand(sum(v*z for v,z in zip(row[k+m:],jb)))
        # Normalize characteristic to the requested value, or first coefficient 1.
        factor=row[0] if wanted is not None else S.Poly(Q,*W).LC()
        try:
            r=valid(Q/factor,Jt/factor,Jx/factor)
            if r:return r
        except ValueError:continue
    return None

def main():
    a=argparse.ArgumentParser();a.add_argument('task');a.add_argument('--method',default='kernel');a.add_argument('--seconds',type=float,default=20);a.add_argument('--budget',type=int,default=2000);v=a.parse_args()
    try:print(json.dumps(search(strict_json(open(v.task,'rb').read()),v.method,v.budget) or {}))
    except (ValueError,TypeError,KeyError,ArithmeticError):print('{}')
if __name__=='__main__':main()
