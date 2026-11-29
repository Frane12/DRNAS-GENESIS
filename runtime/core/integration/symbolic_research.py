"""Typed symbolic research: safe AST, bounded generation, exact polynomial checks.
No eval/sympify of user text; no proof-memory writes; no physical validation.
"""
import itertools
import json
import math
import re
import time
from pathlib import Path
import sympy as S

ZERO=(0,0,0,0,0,0,0) # SI L,M,T,I,temperature,amount,luminous intensity
TIME=(0,0,1,0,0,0,0)
OPS=("add","sub","mul","div","pow","sqrt","abs","sin","cos","exp","log","vector","matrix","dot","cross","outer","transpose","trace","det","norm2","diff","integral","grad","divergence","curl","jacobian","hessian","laplace")
def dim(a,b,sign=1):return tuple(x+sign*y for x,y in zip(a,b))
def scale(a,n):return tuple(x*n for x in a)
def require(ok,msg):
    if not ok:raise ValueError(msg)
def dimension(v):
    require(type(v) is list and len(v) in (3,7) and all(type(x) is int and abs(x)<=12 for x in v),"Invalid dimensions")
    return tuple(v)+(0,)*(7-len(v))
def mat(x):return isinstance(x,S.MatrixBase)
def parts(x):return list(x) if mat(x) else [x]
def mapval(x,f):return x.applyfunc(f) if mat(x) else f(x)
def shape(x):return list(x.shape) if mat(x) else []
def same(a,b):return a[1]==b[1] and shape(a[0])==shape(b[0])
def bounded(x):
    require(sum(int(S.count_ops(v)) for v in parts(x))<=400,"Expression complexity")
    require(not any(v.has(S.zoo,S.oo,-S.oo,S.nan) for v in parts(x)),"Undefined expression")
    return x
def rational(v):
    require(type(v) in (int,str) and len(str(v))<=32 and re.fullmatch(r"[+-]?\d+(?:/[1-9]\d*)?",str(v)) is not None,"Exact rational required")
    return S.Rational(v)
def textval(v):return [[str(v[i,j]) for j in range(v.cols)] for i in range(v.rows)] if mat(v) else str(v)
class Engine:
    def __init__(self,variables):
        require(type(variables) is dict and 1<=len(variables)<=16,"Variables required")
        require(all(type(k) is str and re.fullmatch(r"[A-Za-z][A-Za-z0-9_]{0,23}",k) for k in variables),"Invalid variable names")
        self.vars={k:(S.Symbol(k,real=True),dimension(d)) for k,d in variables.items()}
        self.nodes=0
    def var(self,k):
        require(type(k) is str and k in self.vars,"Unknown variable")
        return self.vars[k]
    def parse(self,e,depth=0):
        self.nodes+=1
        require(self.nodes<=10000 and depth<=18 and type(e) is list and 1<=len(e)<=9 and type(e[0]) is str,"Invalid or oversized AST")
        op=e[0]
        if op=="var":
            require(len(e)==2,"var arity");return self.var(e[1])
        if op=="const":
            require(len(e)==2,"const arity");return rational(e[1]),ZERO
        if op=="matrix":
            require(len(e)==2 and type(e[1]) is list and 1<=len(e[1])<=4 and all(type(r) is list and 1<=len(r)<=4 for r in e[1]) and len({len(r) for r in e[1]})==1,"matrix shape")
            a=[[self.parse(v,depth+1) for v in r] for r in e[1]]
            d=a[0][0][1];require(all(not mat(v) and dd==d for r in a for v,dd in r),"Matrix components must share dimension")
            return S.ImmutableMatrix([[v for v,_ in r] for r in a]),d
        if op=="vector":
            require(2<=len(e)<=5,"vector arity");a=[self.parse(v,depth+1) for v in e[1:]]
            require(all(not mat(v) and d==a[0][1] for v,d in a),"Vector components must share dimension")
            return S.ImmutableMatrix([v for v,_ in a]),a[0][1]
        if op in ("diff","integral","grad","divergence","curl","jacobian","hessian","laplace"):
            require(len(e)==3,"calculus arity");v,d=self.parse(e[1],depth+1)
            names=[e[2]] if op in ("diff","integral") else e[2]
            require(type(names) is list and 1<=len(names)<=4 and all(type(k) is str for k in names) and len(set(names))==len(names),"Invalid coordinates")
            coords=[self.var(k) for k in names];x=[a for a,_ in coords];cd=coords[0][1]
            require(all(dd==cd for _,dd in coords),"Coordinate dimensions must agree")
            if op=="diff":return bounded(mapval(v,lambda u:S.diff(u,x[0]))),dim(d,cd,-1)
            if op=="integral":
                # Exact polynomial antiderivative, avoids unrestricted CAS integration.
                def ant(u):
                    p=S.Poly(u,x[0]);require(p.degree()<=16,"Integral degree bound")
                    return p.integrate().as_expr()
                return bounded(mapval(v,ant)),dim(d,cd)
            if op=="grad":
                require(not mat(v),"Scalar gradient required");return bounded(S.ImmutableMatrix([S.diff(v,k) for k in x])),dim(d,cd,-1)
            if op=="jacobian":
                require(mat(v) and v.cols==1,"Vector Jacobian required");return bounded(v.jacobian(x)),dim(d,cd,-1)
            if op=="hessian":
                require(not mat(v),"Scalar Hessian required");return bounded(S.hessian(v,x)),dim(d,scale(cd,2),-1)
            if op=="laplace":return bounded(mapval(v,lambda u:sum(S.diff(u,k,2) for k in x))),dim(d,scale(cd,2),-1)
            require(mat(v) and v.shape==(len(x),1),"Vector field dimension mismatch")
            if op=="divergence":return bounded(sum(S.diff(v[i],k) for i,k in enumerate(x))),dim(d,cd,-1)
            require(len(x)==3,"Curl requires three coordinates")
            return bounded(S.ImmutableMatrix([S.diff(v[2],x[1])-S.diff(v[1],x[2]),S.diff(v[0],x[2])-S.diff(v[2],x[0]),S.diff(v[1],x[0])-S.diff(v[0],x[1])])),dim(d,cd,-1)
        if op in ("sqrt","abs","sin","cos","exp","log","transpose","trace","det","norm2","pow"):
            require(len(e)==(3 if op=="pow" else 2),"Unary arity");v,d=self.parse(e[1],depth+1)
            if op=="pow":
                n=e[2];require(type(n) is int and -4<=n<=4 and not mat(v),"Scalar bounded integer exponent")
                return bounded(v**n),scale(d,n)
            if op=="sqrt":
                require(not mat(v) and all(n%2==0 for n in d),"Square root dimensions")
                return bounded(S.sqrt(v)),tuple(n//2 for n in d)
            if op=="abs":require(not mat(v),"Scalar abs");return S.Abs(v),d
            if op in ("sin","cos","exp","log"):
                require(d==ZERO and not mat(v),"Dimensionless scalar required");return bounded(getattr(S,op)(v)),ZERO
            require(mat(v),"Matrix/vector required")
            if op=="transpose":return v.T,d
            if op=="norm2":return bounded(sum(u*u for u in v)),scale(d,2)
            require(v.rows==v.cols,"Square matrix required")
            return (bounded(S.trace(v)),d) if op=="trace" else (bounded(v.det()),scale(d,v.rows))
        require(op in ("add","sub","mul","div","dot","cross","outer") and len(e)==3,"Unknown operator or arity")
        a,da=self.parse(e[1],depth+1);b,db=self.parse(e[2],depth+1)
        if op in ("add","sub"):
            require(same((a,da),(b,db)),"Incompatible sum dimensions or shapes");return bounded(a+b if op=="add" else a-b),da
        if op=="mul":
            require(not(mat(a) and mat(b)) or a.cols==b.rows,"Matrix product shape")
            return bounded(a*b),dim(da,db)
        if op=="div":
            require(not mat(b) and b!=0,"Scalar nonzero denominator required")
            return bounded(a/b),dim(da,db,-1)
        require(mat(a) and mat(b) and a.cols==b.cols==1,"Vector operands required")
        if op=="outer":return bounded(a*b.T),dim(da,db)
        require(a.shape==b.shape,"Vector shape mismatch")
        if op=="dot":return bounded(a.dot(b)),dim(da,db)
        require(a.rows==3,"Cross product requires three components")
        return bounded(a.cross(b)),dim(da,db)
    def exact_zero(self,v):
        # Polynomial identity only: no rational cancellation hiding excluded domains.
        # Domain restrictions remain separately reported for non-polynomial expressions.
        try:return all(S.Poly(u,*[x for x,_ in self.vars.values()]).is_zero for u in parts(v))
        except (S.PolynomialError,ValueError):return None
    def polynomial(self,v):
        try:
            for u in parts(v):S.Poly(u,*[x for x,_ in self.vars.values()])
            return True
        except (S.PolynomialError,ValueError):return False

def example():
    x=["var","x"];y=["var","y"];w=["var","w"]
    return {"variables":{"x":[0,0,0],"y":[0,0,0],"w":[0,0,-1]},"seeds":[x,y,["pow",x,2],["pow",y,2]],"coordinates":["x","y"],"field":[["mul",["const",-1],["mul",w,y]],["mul",w,x]],"target_dimension":[0,0,0],"budget":350,"rounds":2}


def discover_invariants(task,out,seconds):
    """SAT-inspired bounded relational closure on a typed polynomial ODE.

    Each homogeneous dimension block gives an exact coefficient relation.
    The nullspace combines local monomials without enumerating global formulas.
    Research-only until a separately registered NHC checker is connected.
    """
    from fractions import Fraction
    start=time.monotonic()
    require(type(seconds) in (int,float) and math.isfinite(seconds) and 0<seconds<=600,"Invalid deadline")
    require(not set(task)-{"variables","coordinates","field","discovery_degree","target_dimension"},"Unknown discovery field")
    degree=task["discovery_degree"]
    require(type(degree) is int and 1<=degree<=4,"Discovery degree 1..4")
    eng=Engine(task["variables"])
    names=task["coordinates"]
    require(type(names) is list and 1<=len(names)<=4 and all(type(k) is str for k in names) and len(set(names))==len(names),"Invalid coordinates")
    require(len(eng.vars)<=6,"At most six symbols")
    coords=[eng.var(k) for k in names]
    xs=[x for x,_ in coords]
    all_symbols=[x for x,_ in eng.vars.values()]
    asts=task["field"]
    require(type(asts) is list and len(asts)==len(xs),"Field shape")
    def safe(e):
        if not isinstance(e,list):return True
        if e and isinstance(e[0],str) and e[0] in ("div","sqrt","log","abs","sin","cos","exp"):return False
        if e and e[0]=="pow" and (type(e[-1]) is not int or e[-1]<0):return False
        return all(safe(v) for v in e if isinstance(v,list))
    require(all(safe(a) for a in asts),"Polynomial-only field without domain-sensitive operators")
    field=[eng.parse(a) for a in asts]
    require(all(not mat(v) and d==dim(xd,TIME,-1) for (v,d),(_,xd) in zip(field,coords)),"ODE units")
    polynomials=[S.Poly(f,*all_symbols,domain=S.QQ) for f,_ in field]
    require(all(p.total_degree()<=6 and len(p.terms())<=60 for p in polynomials),"Field complexity")
    target=dimension(task["target_dimension"]) if "target_dimension" in task else None
    def check_time():
        if time.monotonic()-start>=seconds:raise TimeoutError("Discovery deadline")
    # Coordinates only in candidates. Other symbols are fixed parameters.
    groups={}
    for exp in itertools.product(range(degree+1),repeat=len(xs)):
        if not 1<=sum(exp)<=degree:continue
        d=tuple(sum(e*xd[i] for e,(_,xd) in zip(exp,coords)) for i in range(7))
        if target is None or target==d:groups.setdefault(d,[]).append(exp)
    require(sum(map(len,groups.values()))<=70,"Basis bound")
    def coefficient_map(poly):
        return {tuple(p):Fraction(str(c)) for p,c in poly.terms() if c}
    field_maps=[coefficient_map(p) for p in polynomials]
    # Separate sparse arithmetic replay of the derivative from original field coefficients.
    positions=[all_symbols.index(x) for x in xs]
    def replay(terms):
        residual={}
        for exp,c in terms:
            full=[0]*len(all_symbols)
            for pos,e in zip(positions,exp):full[pos]=e
            for i,pos in enumerate(positions):
                if not full[pos]:continue
                factor=c*full[pos]; reduced=full.copy();reduced[pos]-=1
                for pe,pc in field_maps[i].items():
                    key=tuple(a+b for a,b in zip(reduced,pe))
                    residual[key]=residual.get(key,Fraction(0))+factor*pc
        return {k:v for k,v in residual.items() if v}
    candidates=[];blocks=[];complete=True
    try:
        for d,basis in sorted(groups.items()):
            check_time()
            monomials=[S.prod(x**e for x,e in zip(xs,p)) for p in basis]
            columns=[]
            for m in monomials:
                check_time()
                columns.append(S.Poly(S.expand(sum(S.diff(m,x)*f for x,(f,_) in zip(xs,field))),*all_symbols,domain=S.QQ))
            keys=sorted(set().union(*(set(p.monoms()) for p in columns)))
            matrix=S.Matrix(len(keys),len(basis),lambda i,j:columns[j].coeff_monomial(keys[i]))
            require(matrix.rows*matrix.cols<=100000,"Relation matrix bound")
            vectors=matrix.nullspace()
            check_time()
            blocks.append({"dimension":list(d),"rows":matrix.rows,"columns":matrix.cols,"nullity":len(vectors)})
            for v in vectors:
                check_time()
                terms=[(e,Fraction(str(c))) for e,c in zip(basis,v) if c]
                if not terms or replay(terms):raise ValueError("Sparse residual replay failed")
                expr=S.expand(sum(c*m for c,m in zip(v,monomials)))
                candidates.append({"expression":str(expr),"terms":[{"powers":list(e),"coefficient":str(c)} for e,c in terms],"dimension":list(d),"lie_derivative":"0","status":"EXACT_SPARSE_REPLAY"})
    except TimeoutError:
        complete=False
    result={"module":"MATHPHY-DISCOVERY-01","job_state":"COMPLETED","verdict":"RESEARCH_ONLY" if candidates else "UNKNOWN","claims":[],"physical_validation":False,"memory":{"write":"NOT_STORED"},"invariant_candidates":candidates,"relation_blocks":blocks,"search_complete_within_basis":complete,"cdcl_calls":0,"scope":"Rational polynomial autonomous ODE, coordinate-only homogeneous polynomial basis; other symbols constant; degree <= requested bound.","limitations":["Independent arithmetic replay is local; no registered NHC certificate or scientific novelty claim.","No PDE, arbitrary operators, or global completeness claim; no proof-memory writes."],"elapsed_s":time.monotonic()-start}
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    (out/"symbolic_research.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    return result


def discover_adaptive(task,out,seconds):
    """Degree escalation and proof-bound algebraic working memory (local only)."""
    require(type(task) is dict and task.get("discovery_adaptive") is True,"Adaptive flag must be true")
    require(type(seconds) in (int,float) and math.isfinite(seconds) and 0<seconds<=600,"Invalid deadline")
    start=time.monotonic()
    base={k:v for k,v in task.items() if k!="discovery_adaptive"}
    maximum=base["discovery_degree"]
    require(type(maximum) is int and 1<=maximum<=4,"Discovery degree 1..4")
    require(type(base.get("coordinates")) is list and 1<=len(base["coordinates"])<=4,"Coordinates required")
    eng=Engine(base["variables"])
    xs=[eng.var(k)[0] for k in base["coordinates"]]
    generators=[]; closure=[]; rounds=[]; last=None; discarded=0
    def poly(candidate):
        return S.Poly(sum(S.Rational(t["coefficient"])*S.prod(x**e for x,e in zip(xs,t["powers"])) for t in candidate["terms"]),*xs,domain=S.QQ)
    def member(p,known):
        if not known:return False
        keys=sorted(set(p.monoms()).union(*(set(q.monoms()) for q in known)))
        mat=S.Matrix([[q.coeff_monomial(k) for q in known] for k in keys])
        rhs=S.Matrix([p.coeff_monomial(k) for k in keys])
        return mat.rank()==mat.row_join(rhs).rank()
    def rebuild(degree):
        # Products of previously verified invariants remain invariants by Leibniz.
        # Use only bounded products; span membership proves redundancy, absence does not prove algebraic independence.
        pool={};pending=[(S.Poly(1,*xs,domain=S.QQ),0)]
        polys=[poly(g) for g in generators]
        while pending and len(pool)<256 and time.monotonic()-start<seconds:
            p,i=pending.pop()
            for j in range(i,len(polys)):
                q=p*polys[j]
                if q.total_degree()>degree:continue
                key=tuple(q.terms())
                if key in pool:continue
                pool[key]=q;pending.append((q,j))
                if len(pool)>=256:break
        return list(pool.values())
    for degree in range(1,maximum+1):
        remaining=seconds-(time.monotonic()-start)
        if remaining<=0:break
        result=discover_invariants(dict(base,discovery_degree=degree),out,remaining)
        last=result
        if not result["search_complete_within_basis"]:break
        closure=rebuild(degree)
        added=0;redundant=0; classified=True
        for candidate in result["invariant_candidates"]:
            if time.monotonic()-start>=seconds:classified=False;break
            p=poly(candidate)
            # Cross-dimension linear combinations are never used as a scientific claim:
            # all polynomials in this span already have zero Lie derivative.
            if member(p,closure):
                redundant+=1;discarded+=1;continue
            generators.append(candidate);added+=1
            closure=rebuild(degree)
        rounds.append({"degree":degree,"basis_nullity":len(result["invariant_candidates"]),"new_generators":added,"redundant":redundant,"classification_complete":classified})
        if not classified:break
    if last is None:
        last={"module":"MATHPHY-DISCOVERY-01","job_state":"COMPLETED","verdict":"UNKNOWN","claims":[],"physical_validation":False,"memory":{"write":"NOT_STORED"},"invariant_candidates":[],"relation_blocks":[],"cdcl_calls":0,"scope":"No completed search"}
    last.update(module="MATHPHY-DISCOVERY-02",adaptive_rounds=rounds,working_memory_generators=generators,
                redundant_candidates=discarded,search_complete_within_basis=bool(len(rounds)==maximum and rounds[-1]["classification_complete"]),
                limitations=["Bounded products and rational linear span only; generators are not necessarily algebraically or functionally independent.","Local exact replay, no registered independent NHC certificate, no durable proof memory or physical validity claim."],
                elapsed_s=time.monotonic()-start)
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    (out/"symbolic_research.json").write_text(json.dumps(last,indent=2,allow_nan=False))
    return last

def run(task,out,seconds=60):
    if isinstance(task,dict) and "discovery_auto" in task:
        from .auto_discovery import run as automatic
        return automatic(task,out,seconds)
    if isinstance(task,dict) and "discovery_operators" in task:
        from .operator_discovery import run as discover_operators
        return discover_operators(task,out,seconds)
    if isinstance(task,dict) and "discovery_adaptive" in task:return discover_adaptive(task,out,seconds)
    if isinstance(task,dict) and "discovery_degree" in task:return discover_invariants(task,out,seconds)
    if not task:task=example()
    require(type(task) is dict and not set(task)-{"variables","expressions","seeds","coordinates","field","target_dimension","budget","rounds"},"Unknown symbolic task field")
    require(type(seconds) in (int,float) and math.isfinite(seconds) and 0<seconds<=600,"Invalid deadline")
    start=time.monotonic()
    eng=Engine(task["variables"]);budget=task.get("budget",2000);rounds=task.get("rounds",3)
    require(type(budget) is int and 20<=budget<=20000 and type(rounds) is int and 1<=rounds<=6,"Invalid research limits")
    output=[];rejected=0;attempts=0;pool=[];seen=set();invariants=[];counterexamples=[]
    target=dimension(task["target_dimension"]) if "target_dimension" in task else None
    coords=task.get("coordinates",[])
    require(type(coords) is list and len(coords)<=4 and all(type(k) is str for k in coords) and len(set(coords))==len(coords),"Invalid coordinates")
    xx=[eng.var(k) for k in coords]
    field=None
    if "field" in task:
        require(1<=len(xx)<=4 and type(task["field"]) is list and len(task["field"])==len(xx),"Field shape")
        field=[eng.parse(a) for a in task["field"]]
        require(all(not mat(v) and d==dim(xd,TIME,-1) for (v,d),(_,xd) in zip(field,xx)),"ODE units")
    def add(e,explicit=False):
        nonlocal attempts,rejected
        if attempts>=budget or time.monotonic()-start>=seconds:return False
        attempts+=1;eng.nodes=0
        try:
            v,d=eng.parse(e)
            require(all(abs(k)<=24 for k in d),"Dimension bound")
        except (ValueError,TypeError,S.PolynomialError,ZeroDivisionError,NotImplementedError):
            if explicit:raise
            rejected+=1;return True
        key=(S.srepr(v),d)
        if key in seen:return True
        seen.add(key);pool.append((e,v,d))
        if len(output)<100 or explicit:output.append({"ast":e,"expression":textval(v),"dimension":list(d),"shape":shape(v),"domain":"POLYNOMIAL_ALL_REAL" if eng.polynomial(v) and not contains_domain_sensitive(e) else "DOMAIN_NOT_CERTIFIED"})
        if field and not mat(v) and (target is None or d==target) and any(v.has(x) for x,_ in xx):
            # Do not assert identities for expressions with division, roots or transcendental domains.
            if not contains_domain_sensitive(e) and eng.polynomial(v) and all(eng.polynomial(f) and not contains_domain_sensitive(ast) for (f,_),ast in zip(field,task["field"])):
                lie=S.expand(sum(S.diff(v,x)*f for (x,_),(f,_) in zip(xx,field)))
                if eng.exact_zero(lie) is True:
                    if len(invariants)<30:invariants.append({"ast":e,"expression":str(v),"lie_derivative":str(lie),"status":"LOCAL_EXACT_POLYNOMIAL_CHECK","scope":"Specified polynomial ODE only; not independent NHC proof"})
                elif len(counterexamples)<20:
                    # Exact rational witnesses, only if nonzero after substitution.
                    for k in range(1,7):
                        sub={x:S.Integer(k+i) for i,(x,_) in enumerate(eng.vars.values())}
                        z=lie.subs(sub)
                        if z.is_number and z!=0:
                            counterexamples.append({"ast":e,"point":{str(x):str(y) for x,y in sub.items()},"lie_value":str(z)});break
        return True
    def contains_domain_sensitive(e):
        if not isinstance(e,list):return False
        if e and isinstance(e[0],str) and (e[0] in ("div","sqrt","log","abs","sin","cos","exp") or e[0]=="pow" and e[-1]<0):return True
        return any(contains_domain_sensitive(x) for x in e if isinstance(x,list))
    ex=task.get("expressions",[]);seeds=task.get("seeds",[])
    require(type(ex) is list and len(ex)<=64 and type(seeds) is list and len(seeds)<=32,"Input expression limits")
    for e in ex+seeds:
        if not add(e,True):break
    if not pool:
        for k in eng.vars:add(["var",k])
    # Diverse bounded grammar: no target formula inserted; expand combinations and calculus.
    for _ in range(rounds):
        if attempts>=budget or time.monotonic()-start>=seconds:break
        before=len(pool);front=pool[:48]
        for (a,v,da),(b,w,db) in itertools.combinations_with_replacement(front,2):
            for op in ("add","sub","mul","div","dot","cross","outer"):
                if not add([op,a,b]):break
            if attempts>=budget or time.monotonic()-start>=seconds:break
        for a,v,d in front:
            for op in ("norm2","trace","det","transpose","sqrt","abs","sin","cos","exp","log"):
                if not add([op,a]):break
            for n in (2,3,-1):
                if not add(["pow",a,n]):break
            for k in coords:
                for op in ("diff","integral"):
                    if not add([op,a,k]):break
            if coords:
                for op in ("grad","divergence","curl","jacobian","hessian","laplace"):
                    if not add([op,a,coords]):break
            if attempts>=budget or time.monotonic()-start>=seconds:break
        if len(pool)==before:break
    result={"module":"MATH-PHY-FREEDOM-01","job_state":"COMPLETED","verdict":"RESEARCH_ONLY","claims":[],"physical_validation":False,"memory":{"write":"NOT_STORED"},"operators":list(OPS),"generated_unique":len(pool),"attempts":attempts,"rejected":rejected,"expressions":output,"invariant_candidates":invariants,"counterexamples":counterexamples,"budget_exhausted":attempts>=budget or time.monotonic()-start>=seconds,"limitations":["Bounded scalar/vector/rank-2 homogeneous-unit AST; no arbitrary code, arbitrary tensor rank, general PDE or unrestricted integration.","Exact polynomial identity checks are local to the submitted ODE; no independent NHC certificate or physical claim.","Domain-sensitive expressions are research-only; no automatic promotion. No claim of exhaustiveness."],"elapsed_s":time.monotonic()-start}
    out=Path(out);out.mkdir(parents=True,exist_ok=True);(out/"symbolic_research.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    return result

if __name__=="__main__":
    import sys
    req=json.loads(Path(sys.argv[1]).read_text())
    result=run(req["task"],Path(sys.argv[2]),float(sys.argv[3]))
    print(json.dumps(result,allow_nan=False))
