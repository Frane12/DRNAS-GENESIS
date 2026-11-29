"""AR06 candidate search. Only ar06_kernel may authorize a scientific claim."""
import itertools,time
import sympy as S
from . import ar06_kernel as K

def sym(p,X):return S.Add(*(S.Rational(c)*S.prod(x**k for x,k in zip(X,e)) for e,c in p.items()))
def poly(e,X):return S.Poly(S.expand(e),*X,domain=S.QQ)
def rows(e,X):return [[str(c),list(k)] for k,c in poly(e,X).terms() if c]
def encode_squares(s,X):return [[str(w),rows(p,X)] for w,p in s]
def quad_matrix(e,X):return S.hessian(e,X)/2

def ldl(M,X):
    M=S.Matrix(M);n=len(X);out=[]
    for i in range(n):
        w=M[i,i]
        if w<0:raise ValueError('negative pivot')
        if w==0:
            if any(M[i,j]!=0 for j in range(i+1,n)):raise ValueError('indefinite zero pivot')
            continue
        v=[M[i,j]/w for j in range(i,n)]
        out.append((w,sum(v[j-i]*X[j] for j in range(i,n))))
        for j in range(i+1,n):
            for k in range(i+1,n):M[j,k]-=w*v[j-i]*v[k-i]
    return out

def decompose(e,X):
    p=poly(e,X);blocks={};out=[]
    for k,c in p.terms():
        if not c:continue
        d=sum(k);blocks[d]=blocks.get(d,0)+c*S.prod(x**a for x,a in zip(X,k))
    for d,b in sorted(blocks.items()):
        if d==2:
            M=quad_matrix(b,X);ld=ldl(M,X)
            alpha=min(M[i,i] for i in range(len(X)))/2
            # Add explicit positive axis terms whenever the quadratic block is PD.
            for _ in range(24):
                if alpha<=0:break
                try:ld=ldl(M-alpha*S.eye(len(X)),X)+[(alpha,x) for x in X];break
                except ValueError:alpha/=2
            out.extend(ld);continue
        terms=poly(b,X).terms()
        if all(c>0 and all(a%2==0 for a in k) and sum(k)>0 for k,c in terms):
            out.extend((c,S.prod(x**(a//2) for x,a in zip(X,k))) for k,c in terms);continue
        c,fac=S.factor_list(b,*X)
        if c>0 and all(k%2==0 for _,k in fac) and fac:
            out.append((c,S.prod(f**(k//2) for f,k in fac)));continue
        raise ValueError('no exact supported SOS decomposition')
    return out

def v_certificate(V,X):
    terms=poly(V,X).as_dict();n=len(X);pure=[]
    for i in range(n):
        candidates=[(k[i],c) for k,c in terms.items() if k[i]>0 and sum(k)==k[i] and k[i]%2==0 and c>0]
        if not candidates:raise ValueError('no positive axis term')
        pure.append(min(candidates))
    lower=[(c/2,k//2) for k,c in pure]
    for _ in range(24):
        L=sum(w*x**(2*k) for x,(w,k) in zip(X,lower))
        try:return [[str(w),k] for w,k in lower],encode_squares(decompose(V-L,X),X)
        except ValueError:lower=[(w/2,k) for w,k in lower]
    raise ValueError('no certified coercive lower bound')

def monomials(X,d):
    for k in itertools.product(range(d+1),repeat=len(X)):
        if sum(k)<=d:yield S.prod(x**a for x,a in zip(X,k))

def invariance(fs,F,X):
    """Exact differential-ideal identities, bounded Lie depth/multiplier degree."""
    if not fs or len(fs)>30:return None
    gs_by=[[p] for p in fs]
    for depth in range(4):
        gs=[p for seq in gs_by for p in seq]
        for md in (0,1,2):
            mons=list(monomials(X,md)); columns=[(i,m,poly(g*m,X).as_dict()) for i,g in enumerate(gs) if g!=0 for m in mons]
            ks=sorted(set().union(*(set(p) for _,_,p in columns))) if columns else []
            if len(ks)*len(columns)>60000:continue
            if not columns:continue
            opts=[[k for k in ks if 1<=k[i]<=12 and sum(k)==k[i]] for i in range(len(X))]
            if any(not o for o in opts):continue
            mat=S.Matrix([[p.get(k,0) for _,_,p in columns] for k in ks]);out=[]
            for i,op in enumerate(opts):
                for k in sorted(op,key=sum):
                    try:
                        sol,pars=mat.gauss_jordan_solve(S.Matrix([int(l==k) for l in ks]));sol=sol.subs({p:0 for p in pars})
                    except ValueError:continue
                    ms=[S.S(0)]*len(gs)
                    for v,(j,m,_) in zip(sol,columns):ms[j]+=v*m
                    out.append({'power':k[i],'multipliers':[rows(m,X) for m in ms]});break
                else:
                    # Real-domain refinement: isolate a pure-axis polynomial in the
                    # differential ideal. A strictly positive even factor can be
                    # cancelled over R, not over C. The checker proves positivity.
                    other=[j for j,k in enumerate(ks) if k[i]==0 or sum(k)!=k[i]]
                    if len(columns)>180:break
                    for sol in (mat[other,:].nullspace() if other else [S.eye(len(columns))[:,j] for j in range(len(columns))]):
                        vals=mat*sol;pairs=[(k[i],v) for k,v in zip(ks,vals) if v]
                        if not pairs or any(k[i]==0 or sum(k)!=k[i] for k,v in zip(ks,vals) if v):continue
                        low=min(k for k,v in pairs);lead=next(v for k,v in pairs if k==low)
                        if not 1<=low<=12 or any((k-low)%2 or k-low>12 or v/lead<=0 for k,v in pairs):continue
                        sol=sol/lead;ms=[S.S(0)]*len(gs)
                        for v,(j,m,_) in zip(sol,columns):ms[j]+=v*m
                        factor=sum(v/lead*X[i]**(k-low) for k,v in pairs)
                        out.append({'power':low,'multipliers':[rows(m,X) for m in ms],'positive_factor':rows(factor,X)});break
                    else:break
            if len(out)==len(X):return depth,out
        if depth<3:
            for seq in gs_by:
                p=S.expand(sum(S.diff(seq[-1],x)*f for x,f in zip(X,F)))
                if poly(p,X).total_degree()>24 or len(poly(p,X).terms())>400:return None
                seq.append(p)
    return None

def quadratic(F,X):
    n=len(X);A=S.Matrix(F).jacobian(X).subs({x:0 for x in X});zs=S.symbols('p:'+str(n*(n+1)//2));P=S.zeros(n);k=0
    for i in range(n):
        for j in range(i,n):P[i,j]=P[j,i]=zs[k];k+=1
    sol=S.linsolve(list(A.T*P+P*A+S.eye(n)),zs)
    if sol is S.EmptySet or not sol:raise ValueError('Lyapunov equation inconsistent')
    values=next(iter(sol));values=[v.subs({z:0 for z in zs}) for v in values];P=P.subs(dict(zip(zs,values)))
    if not all(v.is_Rational for v in P):raise ValueError('nonrational quadratic')
    return S.expand((S.Matrix(X).T*P*S.Matrix(X))[0])

def diagonal_lp(F,X):
    """Heuristic LP chooses rational candidate; never used as proof."""
    import numpy as np
    from scipy.optimize import linprog
    bs=[x**k for x in X for k in (2,4,6,8)]
    ds=[poly(-sum(S.diff(b,x)*f for x,f in zip(X,F)),X).as_dict() for b in bs]
    ks=sorted(set().union(*(set(d) for d in ds)));eq=[];ub=[];rhs=[]
    for k in ks:
        row=[float(d.get(k,0)) for d in ds]
        if any(e%2 for e in k):eq.append(row)
        else:ub.append([-c for c in row]);rhs.append(0)
    for i in range(len(X)):
        ub.append([-int(j//4==i) for j in range(len(bs))]);rhs.append(-1)
    res=linprog([1,2,3,4]*len(X),A_ub=np.array(ub),b_ub=np.array(rhs),A_eq=np.array(eq) if eq else None,b_eq=np.zeros(len(eq)) if eq else None,bounds=(0,None),method='highs')
    if not res.success:raise ValueError('no LP candidate')
    from fractions import Fraction
    return S.expand(sum(S.Rational(Fraction(float(v)).limit_denominator(100000))*b for v,b in zip(res.x,bs)))

def analyze(task):
    trace=[]
    try:n,Fk=K.parse(task)
    except (ValueError,TypeError,KeyError,ArithmeticError) as e:return {'status':'UNKNOWN','reason':str(e),'trace':trace}
    X=S.symbols('u:'+str(n));F=[sym(p,X) for p in Fk];base={'schema':K.SCHEMA,'task_sha256':K.digest(task)}
    def finish(c,label):
        p=K.verify(task,c);trace.append({'strategy':label,'outcome':'VERIFIED','claim':p['claim']});return {'status':'VERIFIED','certificate':c,'verified':p,'trace':trace}
    for i in range(n):
        try:return finish(dict(base,mode='axis_instability',axis=i),'NEMESIS invariant ray')
        except ValueError:pass
    trace.append({'strategy':'NEMESIS invariant ray','outcome':'no witness'})
    fallback=[];seen=set()
    for name,make in [('Euclidean',lambda:sum(x*x for x in X)),('quadratic Lyapunov equation',lambda:quadratic(F,X)),('polynomial coefficient synthesis',lambda:diagonal_lp(F,X))]:
        try:
            V=S.expand(make());key=str(V)
            if key in seen:trace.append({'strategy':name,'outcome':'duplicate'});continue
            seen.add(key);L,W=v_certificate(V,X);c=dict(base,V_lower=L,V_squares=W)
            D=S.expand(-sum(S.diff(V,x)*f for x,f in zip(X,F)))
            # Save a local proof as a fallback, not as evidence for a global claim.
            R=poly(D-sum(x*x for x in X),X).as_dict()
            if all(k==2 for k in map(sum,poly(V,X).as_dict())) and all(sum(k)>=3 for k in R):
                B=sum(abs(v) for v in R.values());r=min(S.S(1),1/(2*B)) if B else S.S(1)
                lc=dict(c,mode='local',radius=str(r));K.verify(task,lc);fallback.append((2,lc,name+' local bound'))
            ds=decompose(D,X);c['D_squares']=encode_squares(ds,X)
            strict=dict(c,mode='global_strict')
            try:return finish(strict,name+' strict')
            except ValueError:pass
            inv=invariance([p for _,p in ds],F,X)
            if inv:
                depth,ids=inv;return finish(dict(c,mode='global_lasalle',lie_depth=depth,identities=ids),name+' LaSalle')
            sc=dict(c,mode='stable');p=K.verify(task,sc)
            if p['claim']=='LYAPUNOV_STABLE_NOT_ATTRACTING':return finish(sc,name+' conservation')
            fallback.append((1,sc,name+' nonincrease'));trace.append({'strategy':name,'outcome':'semidefinite only'})
        except (ValueError,TypeError,KeyError,ArithmeticError,NotImplementedError,S.PolynomialError) as e:trace.append({'strategy':name,'outcome':'UNKNOWN','reason':str(e)})
    if fallback:
        _,c,label=max(fallback,key=lambda r:r[0]);return finish(c,label)
    return {'status':'UNKNOWN','reason':'no supported certificate','trace':trace}
