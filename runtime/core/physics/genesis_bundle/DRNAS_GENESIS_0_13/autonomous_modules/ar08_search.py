"""AR08 graph discovery: AR07 Lie nullspaces, then Darboux level search.
Search is heuristic and bounded; only independent exact checker authorizes results.
"""
import sympy as S
from . import ar08_kernel as K
from . import ar07_kernel as I
from .ar07_search import null_basis, analyze as ar07
from .ar06_search import sym, poly, rows, analyze as ar06

def graphs_from_basis(b,X,initial):
    """Search exact linear combinations of first integrals for a unit pivot."""
    ps=[poly(p,X).as_dict() for p in b];n=len(X);out=[]
    if not ps:return out
    for i,x in enumerate(X):
        target=tuple(int(j==i) for j in range(n))
        keys=sorted({target}|{e for p in ps for e in p if e[i]})
        A=S.Matrix([[p.get(e,0) for p in ps] for e in keys]);rhs=S.Matrix([int(e==target) for e in keys])
        try:sol,pars=A.gauss_jordan_solve(rhs)
        except ValueError:continue
        sol=sol.subs(dict.fromkeys(pars,0));H=S.expand(sum(v*p for v,p in zip(sol,b)))
        H-=H.subs(dict(zip(X,initial)));g=S.expand(x-H);Y=X[:i]+X[i+1:]
        if x in g.free_symbols:continue
        out.append(({'eliminate':i,'graph':rows(g,Y),'cofactor':[]},'polynomial invariant linear combination'))
    return out

def graphs_darboux(t,X,initial):
    r=ar07(t)
    if r['status']!='VERIFIED':return [],r['status']
    c=r['certificate'];n=len(X);d=t['max_degree'];out=[];H=[];point=dict(zip(X,initial))
    for law in c['rational_laws']:
        p,q,h=[sym(I.decode(law[k],n,16),X) for k in ('numerator','denominator','cofactor')]
        p0,q0=p.subs(point),q.subs(point)
        if p0 or q0:H.append((S.expand(q0*p-p0*q),h,'rational invariant level'))
        if not p0:H.append((p,h,'Darboux zero set'))
        if not q0:H.append((q,h,'Darboux zero set'))
    for law in c['exponential_laws']:
        p=sym(I.decode(law['polynomial'],n,d),X)
        if p.subs(point)==0:H.append((p,S.Rational(law['rate']),'Darboux zero set'))
    seen=set()
    for P,h,method in H:
        if P==0:continue
        for i,x in enumerate(X):
            a=S.diff(P,x)
            if not a.is_Rational or a==0:continue
            g=S.expand(x-P/a);key=(i,str(g),str(h))
            if x in g.free_symbols or key in seen:continue
            seen.add(key);out.append(({'eliminate':i,'graph':rows(g,X[:i]+X[i+1:]),'cofactor':rows(h,X)},method))
    return out,r['status']

def find_stability(X,F):
    n=len(X);xs=S.symbols(X);fs=[sym(f,xs) for f in F];z=[S.S(0)]*n
    equilibria=[]
    if all(f.subs(dict(zip(xs,z)))==0 for f in fs):equilibria.append(z)
    if n==1:
        if fs[0]!=0:
            for e in poly(fs[0],xs).ground_roots():
                if [e] not in equilibria:equilibria.append([e])
        for e in equilibria:
            D=poly(-xs[0]*fs[0].subs(xs[0],xs[0]+e[0]),xs)
            if not D.is_zero and all(a>0 and k[0]>=2 and k[0]%2==0 for k,a in D.terms()):return {'mode':'scalar_sign','equilibrium':[str(v) for v in e]}
        return None
    if all(poly(f,xs).total_degree()<=1 for f in fs):
        A=S.Matrix(fs).jacobian(xs)
        if A.det()!=0:
            e=list(A.inv()*(-S.Matrix([f.subs(dict(zip(xs,z))) for f in fs])))
            if e not in equilibria:equilibria.append(e)
    if n not in (2,3) or any(poly(f,xs).total_degree()>7 for f in fs):return None
    for e in equilibria[:2]:
        t={'kind':'lyapunov','variables':X,'field':[K.encode(f) for f in F],'equilibrium':[str(v) for v in e]}
        r=ar06(t)
        if r['status']=='VERIFIED':return {'mode':'ar06','equilibrium':t['equilibrium'],'certificate':r['certificate']}
    return None

def find_ambient_instability(t,v):
    if not v['stability']:return None
    X,F,_,_=K.parse(t);xs=S.symbols(X);fs=[sym(p,xs) for p in F]
    e=list(map(S.Rational,v['stability']['original_equilibrium']));A=S.Matrix(fs).jacobian(xs).subs(dict(zip(xs,e)))
    for lam in A.eigenvals():
        if lam.is_Rational and lam>0:
            basis=(A-lam*S.eye(len(xs))).nullspace()
            if basis:return {'eigenvalue':str(lam),'eigenvector':[str(a) for a in basis[0]]}
    return None

def analyze(t):
    trace=[]
    try:X,F,x0,d=K.parse(t)
    except (ValueError,TypeError,KeyError,ArithmeticError) as e:return {'status':'UNKNOWN','reason':str(e),'trace':trace}
    cert={'schema':K.SCHEMA,'task_sha256':K.digest(t),'stages':[],'stability':None,'ambient_instability':None}
    while len(X)>1:
        n=len(X);xs=S.symbols(X);initial=list(map(S.Rational,x0));fs=[sym(p,xs) for p in F]
        if any(poly(f,xs).total_degree()>5 for f in fs):trace.append({'strategy':'stop','reason':'reduced field exceeds AR07 degree bound'});break
        m=[S.prod(x**a for x,a in zip(xs,e)) for e in I.mons(n,d)][1:]
        b=null_basis([K.lie({e:K.Q(1)},F) for e in I.mons(n,d)[1:]],m,xs)
        candidates=graphs_from_basis(b,xs,initial)
        trace.append({'strategy':'AR07 exact Lie nullspace and pivot combinations','dimension':n,'basis_size':len(b),'candidates':len(candidates)})
        def valid(candidates):
            v=[]
            for s,method in candidates:
                try:Y,G,y0,i,g=K.step(X,F,x0,s)
                except (ValueError,TypeError,KeyError,ArithmeticError):continue
                score=(max((sum(e) for f in G for e in f),default=0),sum(len(f) for f in G),max((sum(e) for e in g),default=0),len(g),i)
                v.append((score,s,method,Y,G,y0))
            return v
        v=valid(candidates)
        if not v:
            rt={'kind':'invariants','variables':X,'field':[K.encode(f) for f in F],'max_degree':d}
            candidates,stat=graphs_darboux(rt,xs,initial);v=valid(candidates)
            trace.append({'strategy':'AR07 rational and Darboux fallback','status':stat,'candidates':len(candidates),'valid':len(v)})
        if not v:break
        _,s,method,Y,G,y0=min(v,key=lambda a:a[0]);trace.append({'strategy':'certified graph selection','source':method,'eliminate':X[s['eliminate']],'remaining':Y,'certified_candidates':len(v)})
        trial={**cert,'stages':cert['stages']+[s]}
        try:K.verify(t,trial)
        except (ValueError,TypeError,KeyError,ArithmeticError) as e:trace.append({'strategy':'stop','reason':str(e)});break
        cert=trial;X,F,x0=Y,G,y0
    if not cert['stages']:return {'status':'UNKNOWN','reason':'no certified polynomial graph found within bounded search','trace':trace}
    try:
        st=find_stability(X,F);cert['stability']=st;verified=K.verify(t,cert)
    except (ValueError,TypeError,KeyError,ArithmeticError) as e:
        trace.append({'strategy':'stability','reason':str(e)});cert['stability']=None;verified=K.verify(t,cert)
    trace.append({'strategy':'AR06 or scalar sign stability transfer','success':cert['stability'] is not None})
    try:
        cert['ambient_instability']=find_ambient_instability(t,verified);verified=K.verify(t,cert)
    except (ValueError,TypeError,KeyError,ArithmeticError,NotImplementedError) as e:
        trace.append({'strategy':'ambient instability','reason':str(e)});cert['ambient_instability']=None;verified=K.verify(t,cert)
    trace.append({'strategy':'NEMESIS-style ambient instability eigenpair search','success':cert['ambient_instability'] is not None})
    return {'status':'VERIFIED','certificate':cert,'verified':verified,'trace':trace}
