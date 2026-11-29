"""Bounded construction of commuting differential operators in DRNAS CORE."""
from fractions import Fraction
from itertools import product
import time
import json
from pathlib import Path
import sympy as S

def run(task,out,seconds):
    from .symbolic_research import Engine, require, ZERO, TIME, dim, mat
    start=time.monotonic()
    require(task.get("discovery_operators") is True and not set(task)-{"discovery_operators","operator_degree","variables","coordinates","field"},"Invalid operator task")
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
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    (out/"symbolic_research.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    return result
