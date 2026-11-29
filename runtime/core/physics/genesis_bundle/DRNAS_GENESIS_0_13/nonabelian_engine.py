"""Candidate synthesis from exact jet samples (necessary constraints only)."""
import argparse,json,random
from fractions import Fraction
from sympy import Matrix, Rational, linsolve, symbols
from sympy.polys.domains import QQ_I as G
from nonabelian_domain import parse,basis
from nhc import digest
PAIRS=((0,0),(0,1),(1,1),(0,2),(1,2),(2,2))

def numeric_rows(n,g,z):
    # Direct exact Gaussian-rational matrices, no symbolic polynomial auditor.
    g=G.convert(Rational(str(g)));B=[[[G(a,b) for a,b in row] for row in T] for T in basis(n)]
    def add(X,Y):return [[a+b for a,b in zip(x,y)] for x,y in zip(X,Y)]
    def scale(k,X):return [[k*a for a in x] for x in X]
    def br(X,Y):return [[sum((X[i][k]*Y[k][j]-Y[i][k]*X[k][j] for k in range(n)),G.zero) for j in range(n)] for i in range(n)]
    def mat(v):return [[sum((G.convert(Rational(str(c)))*T[i][j] for c,T in zip(v,B)),G.zero) for j in range(n)] for i in range(n)]
    def inner(X,Y):
        r=-sum((X[i][j]*Y[j][i] for i in range(n) for j in range(n)),G.zero)
        if r.y:raise ArithmeticError('nonreal trace')
        return Rational(str(r.x))
    A,B,P,Q,E,Et,Ex,Etx=[mat(v) for v in z]
    da=add(Et,scale(g,br(A,E)));db=add(Ex,scale(g,br(B,E)))
    C=br(A,B);dc=add(br(da,B),br(A,db))
    dp=add(Etx,scale(g,add(br(P,E),br(B,Et))))
    dq=add(Etx,scale(g,add(br(Q,E),br(A,Ex))))
    X=[P,Q,C];dX=[dp,dq,dc]
    err=[add(dx,scale(-g,br(x,E))) for x,dx in zip(X,dX)]
    rows=[[Rational(str(getattr(T[i][j],part))) for T in err] for i in range(n) for j in range(n) for part in ('x','y')]
    action=[inner(dX[i],X[j])+inner(X[i],dX[j]) for i,j in PAIRS]
    return rows,action

def samples(n,seed,limit):
    rng=random.Random(seed);d=n*n-1
    for _ in range(limit):yield [[rng.randint(-2,2) for _ in range(d)] for _ in range(8)]

def witness(t,f,a,limit=16,seed=35019):
    n,g,_,_=parse(t)
    tested=0
    for z in samples(n,seed,limit):
        tested+=1;r,s=numeric_rows(n,g,z)
        vals=[sum(c*x for c,x in zip(row,f)) for row in r]+[sum(c*x for c,x in zip(s,a))]
        for k,v in enumerate(vals):
            if v:return {'component':k,'jets':z,'value':str(v)},tested
    return None,tested

def fit(rows,n,anchor,active):
    # A solution on the sampled jets does not constitute a proof.
    if 0 not in active:return None
    M=Matrix([[row[i] for i in active] for row in rows]+[[int(i==0) for i in active]])
    rhs=Matrix([0]*len(rows)+[anchor]);vars=symbols('c:'+str(len(active)))
    sol=linsolve((M,rhs),vars)
    if not sol:return None
    v=list(next(iter(sol)));free=set().union(*(x.free_symbols for x in v));v=[x.subs({s:0 for s in free}) for x in v]
    result=[Rational(0)]*n
    for i,c in zip(active,v):result[i]=c
    return result

def generate(t,budget=64,method='full'):
    n,g,f,a=parse(t)
    if g is None:
        # Derive coefficients at three couplings, interpolate degree <=2;
        # the verifier checks the identity for a symbolic, arbitrary real g.
        if budget<3:return None
        values=[]
        for v in (-1,0,1):
            c=generate({**t,'mode':'synthesize','coupling':str(v)},budget,method)
            if c is None:return None
            values.append(c)
        def interpolate(key):
            out=[]
            for lo,mid,hi in zip(*(c[key] for c in values)):
                lo,mid,hi=map(Rational,(lo,mid,hi))
                out.append(list(map(str,(mid,(hi-lo)/2,(hi+lo)/2-mid))))
            return out
        return {'task_sha256':digest(t),'status':'YM_FAMILY_CERTIFIED','tensor_family':interpolate('tensor'),'action_family':interpolate('action')}
    if f is None:
        R=[];S=[]
        for z in samples(n,35117,min(12,budget)):
            r,s=numeric_rows(n,g,z);R.extend(r);S.append(s)
        f=fit(R,3,1,[0,1] if method=='derivative' else [0,1,2]);a=fit(S,6,Rational(1,2),[0,1,2] if method=='derivative' else list(range(6)))
        if f is None or a is None:return None
        ranks=[int(Matrix(R).rank()),int(Matrix(S).rank())]
    else:ranks=None
    w,_=witness(t,f,a,min(16,budget))
    if w and t['mode']=='synthesize':return None
    return {'task_sha256':digest(t),'status':'YM_PAIR_REFUTED' if w else 'YM_PAIR_CERTIFIED','tensor':list(map(str,f)),'action':list(map(str,a)),**({'witness':w} if w else {}),**({'ranks':ranks} if ranks is not None else {})}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--budget',type=int,default=64);p.add_argument('--seconds',type=float,default=20);p.add_argument('--method',choices=('derivative','full'),default='full');args=p.parse_args()
    from nhc import strict_json
    try:
        with open(args.task,'rb') as f:t=strict_json(f.read())
        print(json.dumps(generate(t,args.budget,args.method) or {'status':'UNKNOWN'}))
    except (ValueError,TypeError,ArithmeticError,KeyError):print('{"status":"UNKNOWN"}')
