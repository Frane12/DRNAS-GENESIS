"""AR07 candidate search; SymPy exact nullspace, separately checked by ar07_kernel."""
import itertools, time
import sympy as S
from sympy.polys.matrices import DomainMatrix
from . import ar07_kernel as K
from .ar06_search import sym, poly, rows

def null_basis(columns, m, X):
    keys=sorted(set().union(*(set(p) for p in columns)))
    if not keys:return list(m)
    A=S.MutableSparseMatrix(len(keys),len(m),{})
    ki={e:i for i,e in enumerate(keys)}
    for j,p in enumerate(columns):
        for e,c in p.items():A[ki[e],j]=c
    # Row vectors of exact rational nullspace, independent checker recomputes rank.
    N=DomainMatrix.from_Matrix(A).convert_to(S.QQ).nullspace().to_Matrix()
    out=[]
    for i in range(N.rows):
        v=list(N.row(i));a=next(c for c in v if c);out.append(S.expand(sum(c/a*z for c,z in zip(v,m))))
    return out

def analyze(t):
    trace=[]
    try:n,d,f=K.parse(t)
    except (ValueError,TypeError,KeyError,ArithmeticError) as e:return {'status':'UNKNOWN','reason':str(e),'trace':trace}
    X=S.symbols(t['variables']);F=[sym(p,X) for p in f]
    def L(p):return S.expand(sum(S.diff(p,x)*v for x,v in zip(X,F)))
    m=[S.prod(x**a for x,a in zip(X,e)) for e in K.mons(n,d)]
    lm=[L(p) for p in m]
    columns=[poly(p,X).as_dict() for p in lm]
    b=null_basis(columns[1:],m[1:],X)
    trace.append({'strategy':'polynomial Lie operator nullspace','basis_dimension':len(b),'degree':d})
    # Discover candidate cofactors from divisibility of Lie derivatives of affine forms.
    forms=list(X)
    forms.extend(x+c for x in X for c in [-2,-1,1,2])
    forms.extend(x+s*y for x,y in itertools.combinations(X,2) for s in [-2,-1,1,2])
    hs={}
    for p in forms:
        q,r=S.div(L(p),p,*X,domain=S.QQ)
        if q!=0 and r==0:hs[str(S.expand(q))]=S.expand(q)
    # Constant cofactor candidates from rational eigenvalues of the linearization;
    # products of linear eigenfunctions may also occur. No completeness claim.
    A=S.Matrix(F).jacobian(X).subs(dict.fromkeys(X,0))
    for a in A.eigenvals():
        if a.is_Rational and a!=0:hs[str(a)]=a
    trace.append({'strategy':'Darboux cofactor hypotheses','cofactors_found':len(hs),'affine_probes':len(forms),'cap':48})
    # Product rule: if L(P_i)=h_i P_i, L(P_1 P_2)=(h_1+h_2)P_1 P_2.
    # Compose hypotheses, not accepted laws. The new eigenspace must still be solved and verified.
    base=list(hs.values()); composite={}
    for h in base:
        for k in range(2,d+1):
            q=S.expand(k*h)
            if q!=0 and str(q) not in hs:composite[str(q)]=q
    for a,bh in itertools.combinations(base,2):
        q=S.expand(a+bh)
        if q!=0 and str(q) not in hs:composite[str(q)]=q
    # Prioritize nonconstant composite cofactors, since constant rates are already seeded.
    for k,q in sorted(composite.items(),key=lambda kv:not bool(kv[1].free_symbols)):hs[k]=q
    trace.append({'strategy':'compose cofactor hypotheses using product rule','new_cofactors':len(composite),'searched_cap':48})
    pairs=[];exps=[];seen=set();seenexp=set()
    for h in list(hs.values())[:48]:
        B=null_basis([poly(v-h*p,X).as_dict() for v,p in zip(lm,m)],m,X)
        if len(B)>=2:
            q=B[0]
            for p in B[1:]:
                if len(pairs)>=32:break
                # If the ratio simplifies to a polynomial, the original identities
                # still hold, but do not claim a new rational-only law.
                k=str(S.cancel(p/q));inv=str(S.cancel(q/p))
                if k in seen or inv in seen:continue
                seen.add(k);pairs.append((p,q,h))
        if not h.free_symbols:
            for p in B[:4]:
                if len(exps)>=32:break
                k=(str(p),str(h))
                if k not in seenexp:seenexp.add(k);exps.append((p,h))
    trace.append({'strategy':'exact common cofactor nullspaces','rational_candidates':len(pairs),'exponential_candidates':len(exps)})
    cert={'schema':K.SCHEMA,'task_sha256':K.digest(t),'polynomial_basis':[rows(p,X) for p in b], 'rational_laws':[{'numerator':rows(p,X),'denominator':rows(q,X),'cofactor':rows(h,X)} for p,q,h in pairs],'exponential_laws':[{'polynomial':rows(p,X),'rate':str(h)} for p,h in exps],'independence_point':None,'independence_indices':[]}
    # Try a fixed deterministic set of rational witness points, no numeric rank.
    candidates=[(K.decode(r,n,d),None) for r in cert['polynomial_basis']]+[(K.decode(r['numerator'],n,d),K.decode(r['denominator'],n,d)) for r in cert['rational_laws']]
    points=[tuple([a]*n) for a in (0,1,-1,2,-2)]+[tuple((j+i)%5-2 for j in range(n)) for i in range(5)]
    for pt in points:
        gradients=[];ix=[]
        for i,(p,q) in enumerate(candidates):
            if q is not None and not K.value(q,pt):continue
            g=K.gradient(p,q,pt)
            if K.rank(gradients+[g])>len(gradients):gradients.append(g);ix.append(i)
        if len(ix)>len(cert['independence_indices']):cert['independence_indices']=ix;cert['independence_point']=list(pt)
        if len(ix)==n:break
    try:v=K.verify(t,cert)
    except (ValueError,TypeError,KeyError,ArithmeticError) as e:return {'status':'UNKNOWN','reason':str(e),'trace':trace}
    return {'status':'VERIFIED','certificate':cert,'verified':v,'trace':trace}
