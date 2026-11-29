"""Search using symbolic linear algebra; proof checked separately by NHC."""
import argparse,itertools,json
import sympy as S
from invariant_domain import parse,encode,candidate,nonscalar
from nhc import digest,strict_json
METHODS={'ode':('linear','diagonal','full'),'operator':('diagonal','generator','full')}
def cert(t,a,status='INVARIANT_CERTIFIED',witness=None):
    r={'task_sha256':digest(t),'status':status,'candidate':a}
    if witness is not None:r['witness']=witness
    return r
def expr(p,x):return sum((S.Rational(v.numerator,v.denominator)*S.prod(y**k for y,k in zip(x,e)) for e,v in p.items()),S.S(0))
def terms(p,x):return [[str(c),list(e)] for e,c in S.Poly(p,*x).terms() if c]
def mm(a):return S.Matrix([[S.Rational(v.numerator,v.denominator) for v in row] for row in a])
def matrix_out(a):return [[str(a[i,j]) for j in range(a.cols)] for i in range(a.rows)]
def search(t,method,budget=2000):
    model,requested=parse(t);n=t['n'];kind=t['kind'];x=S.symbols('x0:'+str(n));
    if kind=='ode':
        field=[expr(p,x) for p in model]
        def deriv(p):return S.Poly(sum(S.diff(p,y)*v for y,v in zip(x,field)),*x)
        if requested is not None:
            d=deriv(expr(requested,x));a=encode(requested,kind)
            if d.is_zero:return cert(t,a)
            e,v=d.terms()[0];return cert(t,a,'INVARIANT_REFUTED',{'index':list(e),'value':str(v)})
        if method=='linear':powers=[tuple(int(i==j) for i in range(n)) for j in range(n)]
        elif method=='diagonal':powers=[tuple(2*int(i==j) for i in range(n)) for j in range(n)] if t['degree']>=2 else []
        elif method=='full':powers=[e for e in itertools.product(range(t['degree']+1),repeat=n) if 1<=sum(e)<=t['degree']]
        else:return None
        if not powers or len(powers)>budget:return None
        base=[S.prod(y**k for y,k in zip(x,e)) for e in powers];cols=[dict(deriv(p).terms()) for p in base];rows=sorted(set().union(*(set(c) for c in cols)))
        A=S.Matrix([[c.get(e,0) for c in cols] for e in rows]) if rows else S.zeros(0,len(base))
        ns=A.nullspace()
        if not ns:return None
        return cert(t,terms(sum(v*p for v,p in zip(ns[0],base)),x))
    G=mm(model)
    if requested is not None:
        A=mm(requested);r=A*G-G*A;a=encode(requested,kind)
        for i in range(n):
            for j in range(n):
                if r[i,j]:return cert(t,a,'INVARIANT_REFUTED',{'index':[i,j],'value':str(r[i,j])})
        return cert(t,a)
    if method=='generator':
        A=G if G==G.T else G*G
        if A!=A.T or A==S.eye(n)*A[0,0]:return None
        return cert(t,matrix_out(A))
    if method not in ('diagonal','full'):return None
    pairs=[(i,j) for i in range(n) for j in range(i,n) if method=='full' or i==j]
    if len(pairs)>budget:return None
    base=[]
    for i,j in pairs:
        A=S.zeros(n);A[i,j]=1;A[j,i]=1;base.append(A)
    C=S.Matrix.hstack(*(S.Matrix(n*n,1,list(A*G-G*A)) for A in base))
    for v in C.nullspace():
        A=sum((a*b for a,b in zip(v,base)),S.zeros(n))
        if A!=S.eye(n)*A[0,0]:return cert(t,matrix_out(A))
    return None

def main():
    p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--method',default='full');p.add_argument('--seconds',type=float,default=20);p.add_argument('--budget',type=int,default=2000);a=p.parse_args()
    try:
        t=strict_json(open(a.task,'rb').read());c=search(t,a.method,a.budget);print(json.dumps(c or {}))
    except Exception:print('{}')
if __name__=='__main__':main()
