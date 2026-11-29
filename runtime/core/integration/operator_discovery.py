"""Bounded construction of commuting differential operators in DRNAS CORE."""
from fractions import Fraction
from itertools import product
import time
import json
from pathlib import Path
import sympy as S


def construct_algebra(candidates,allx,positions,check):
    """Exact rational Lie bracket table, independent sparse replay and Jacobi test.
    A nonclosed finite subspace is reported, never promoted to a Lie algebra.
    """
    n=len(positions); r=len(candidates)
    if r>16:return {"state":"UNKNOWN","reason":"ALGEBRA_BASIS_LIMIT","dimension":r}
    if not r:return {"state":"NO_NONZERO_GENERATORS","dimension":0}
    def decode(c):
        return [{tuple(t["powers"]):Fraction(t["coefficient"]) for t in comp} for comp in c["terms"]]
    maps=[decode(c) for c in candidates]
    def diffprod(a,b):
        out={}
        for j,pos in enumerate(positions):
            for e,c in a[j].items():
                for g,h in b.items():
                    if g[pos]:
                        key=tuple(u+v-int(i==pos) for i,(u,v) in enumerate(zip(e,g)))
                        out[key]=out.get(key,Fraction(0))+c*h*g[pos]
        return {e:c for e,c in out.items() if c}
    def bracket(a,b):
        out=[]
        for i in range(n):
            p=diffprod(a,b[i]);q=diffprod(b,a[i])
            out.append({e:p.get(e,0)-q.get(e,0) for e in p.keys()|q.keys() if p.get(e,0)!=q.get(e,0)})
        return out
    keys=sorted({(i,e) for g in maps for i,p in enumerate(g) for e in p})
    mat=S.Matrix([[g[i].get(e,0) for g in maps] for i,e in keys])
    if mat.rank()!=r:raise ValueError("Dependent operator basis")
    constants={}; table=[]; outside=[]
    for i in range(r):
        for j in range(i+1,r):
            check()
            p=bracket(maps[i],maps[j])
            # Separate symbolic derivative path checks the sparse bracket.
            def expr(g):
                return S.Matrix([sum(S.Rational(c.numerator,c.denominator)*S.prod(x**k for x,k in zip(allx,e)) for e,c in comp.items()) for comp in g])
            a=expr(maps[i]);b=expr(maps[j])
            xs=[allx[k] for k in positions]
            if any(S.expand(v)!=0 for v in b.jacobian(xs)*a-a.jacobian(xs)*b-expr(p)):
                raise ValueError("Bracket replay mismatch")
            extra=any((k,e) not in keys for k,comp in enumerate(p) for e in comp)
            coeff=None
            if not extra:
                try:
                    sol,_=mat.gauss_jordan_solve(S.Matrix([p[k].get(e,0) for k,e in keys]))
                    coeff=[Fraction(str(v)) for v in sol]
                except ValueError:pass
            if coeff is None:
                outside.append({"i":i,"j":j,"bracket":[str(v) for v in expr(p)]})
                continue
            # Exact reconstruction in sparse coefficient representation.
            for k in range(n):
                exps=set(p[k])|{e for g in maps for e in g[k]}
                if any(sum(c*g[k].get(e,0) for c,g in zip(coeff,maps))!=p[k].get(e,0) for e in exps):
                    raise ValueError("Structure constant replay mismatch")
            constants[i,j]=coeff;constants[j,i]=[-v for v in coeff]
            if any(coeff):table.append({"i":i,"j":j,"coefficients":[str(v) for v in coeff]})
    if outside:return {"state":"NOT_CLOSED","dimension":r,"outside_span":outside,"nonzero_brackets":table,"jacobi":"NOT_APPLICABLE_TO_TRUNCATED_SPAN"}
    zero=[Fraction(0)]*r
    def c(i,j):return constants.get((i,j),zero)
    from itertools import combinations
    checked=0
    for i,j,k in combinations(range(r),3):
        check()
        for l in range(r):
            residual=sum(c(j,k)[h]*c(i,h)[l]+c(k,i)[h]*c(j,h)[l]+c(i,j)[h]*c(k,h)[l] for h in range(r))
            if residual:raise ValueError("Jacobi identity mismatch")
        checked+=1
    return {"state":"CLOSED_EXACT_LOCAL","dimension":r,"abelian":not table,"nonzero_brackets":table,"jacobi":"PASS","jacobi_triples":checked,"convention":"[Gi,Gj] = Gi(Gj) - Gj(Gi); indexes zero-based"}

def run(task,out,seconds):
    from .symbolic_research import Engine, require, ZERO, TIME, dim, mat
    start=time.monotonic()
    require(task.get("discovery_operators") is True and not set(task)-{"discovery_operators","operator_degree","variables","coordinates","field","discover_algebra"},"Invalid operator task")
    require(type(task.get("discover_algebra",False)) is bool,"Algebra flag must be boolean")
    degree=task.get("operator_degree",1)
    require(type(degree) is int and 0<=degree<=2,"Operator degree 0..2")
    eng=Engine(task["variables"])
    names=task["coordinates"]
    require(type(names) is list and 1<=len(names)<=4 and all(type(k) is str for k in names) and len(set(names))==len(names),"Invalid coordinates")
    require(len(eng.vars)<=6,"At most six symbols")
    coords=[eng.var(k) for k in names]
    require(all(d==ZERO for _,d in coords),"Normalized dimensionless coordinates required")
    xs=[x for x,_ in coords]; allx=[x for x,_ in eng.vars.values()]
    positions=[allx.index(x) for x in xs]; n=len(xs)
    asts=task["field"]
    require(type(asts) is list and len(asts)==n,"Field shape")
    def safe(a):
        if not isinstance(a,list) or not a or a[0] not in ("var","const","add","sub","mul","pow"):return False
        if a[0] in ("var","const"):return len(a)==2
        if a[0]=="pow":return len(a)==3 and type(a[2]) is int and 0<=a[2]<=4 and safe(a[1])
        return len(a)==3 and safe(a[1]) and safe(a[2])
    require(all(safe(a) for a in asts),"Polynomial AST only")
    f=[eng.parse(a) for a in asts]
    require(all(not mat(v) and d==dim(ZERO,TIME,-1) for v,d in f),"Field units")
    ff=S.Matrix([v for v,_ in f]); fp=[S.Poly(v,*allx,domain=S.QQ) for v in ff]
    require(all(p.total_degree()<=6 and len(p.terms())<=60 for p in fp),"Field complexity")
    def check():
        if time.monotonic()-start>=seconds:raise TimeoutError("Operator deadline")
    def sparse(p):
        return {tuple(e):Fraction(str(c)) for e,c in p.terms() if c}
    fm=[sparse(p) for p in fp]
    def directional(a,b):
        result={}
        for j,pos in enumerate(positions):
            for e,c in b[j].items():
                for g,h in a.items():
                    if not g[pos]:continue
                    k=tuple(x+y-(i==pos) for i,(x,y) in enumerate(zip(g,e)))
                    result[k]=result.get(k,Fraction(0))+c*h*g[pos]
        return {k:v for k,v in result.items() if v}
    basis=[]; columns=[]; candidates=[]; complete=False
    try:
        for e in product(range(degree+1),repeat=n):
            if sum(e)>degree:continue
            mon=S.prod(x**k for x,k in zip(xs,e))
            for i in range(n):
                check(); q=S.zeros(n,1);q[i]=mon
                basis.append(q)
                bracket=q.jacobian(xs)*ff-ff.jacobian(xs)*q
                columns.append([S.Poly(S.expand(v),*allx,domain=S.QQ) for v in bracket])
        keys=sorted({(i,e) for col in columns for i,p in enumerate(col) for e in p.monoms()})
        matx=S.Matrix(len(keys),len(basis),lambda i,j:columns[j][keys[i][0]].coeff_monomial(keys[i][1]))
        require(matx.rows*matx.cols<=100000,"Relation matrix bound")
        vectors=matx.nullspace();check()
        for vec in vectors:
            check()
            q=sum((c*b for c,b in zip(vec,basis)),S.zeros(n,1)).applyfunc(S.expand)
            qp=[S.Poly(v,*allx,domain=S.QQ) for v in q];qm=[sparse(p) for p in qp]
            if not any(qm):raise ValueError("Zero operator")
            for i in range(n):
                if directional(qm[i],fm)!=directional(fm[i],qm):raise ValueError("Independent sparse commutator replay failed")
            candidates.append({"coefficients":[str(v) for v in q],"terms":[[{"powers":list(e),"coefficient":str(c)} for e,c in p.items()] for p in qm],"commutator":["0"]*n,"status":"EXACT_SPARSE_REPLAY"})
        complete=True
    except TimeoutError:pass
    result={"module":"MATHPHY-DISCOVERY-03","job_state":"COMPLETED","verdict":"RESEARCH_ONLY" if candidates else "UNKNOWN","claims":[],"physical_validation":False,"memory":{"write":"NOT_STORED"},"operator_candidates":candidates,"coordinates":names,"symbols":[str(x) for x in allx],"operator_degree":degree,"basis_size":len(basis),"search_complete_within_basis":complete,"cdcl_calls":0,"scope":"Polynomial vector fields on normalized coordinates; search for commuting differential operators G=sum g_i partial_i with rational coordinate-polynomial coefficients.","limitations":["No arbitrary tensor/PDE operator synthesis. Local exact replay, no independently registered NHC claim or durable proof memory."],"elapsed_s":time.monotonic()-start}
    if task.get("discover_algebra"):
        result["module"]="MATHPHY-DISCOVERY-04"
        try:
            result["operator_algebra"]=construct_algebra(candidates,allx,positions,check) if complete else {"state":"UNKNOWN","reason":"INCOMPLETE_OPERATOR_SEARCH"}
        except TimeoutError:result["operator_algebra"]={"state":"UNKNOWN","reason":"DEADLINE"}
        result["elapsed_s"]=time.monotonic()-start
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    (out/"symbolic_research.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    return result
