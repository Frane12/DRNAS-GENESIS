"""Frozen MATHPHY Discovery structural campaign; no target formulas in worker input."""
import json
import sys
import tempfile
from pathlib import Path
import sympy as S
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"runtime/core"))
from integration.symbolic_research import run

def V(x):return ["var",x]
def C(x):return ["const",x]
def add(a,b):return ["add",a,b]
def sub(a,b):return ["sub",a,b]
def mul(a,b):return ["mul",a,b]
def pow_(a,n):return ["pow",a,n]
def neg(a):return mul(C(-1),a)
x,y,z,u,v=map(V,("x","y","z","u","v"))
w=V("w")
cases=[
 ("harmonic",["x","v"],[v,mul(C(-4),x)],2,1),
 ("duffing",["x","v"],[v,add(mul(C(-3),x),mul(C(-2),pow_(x,3)))],4,1),
 ("damped",["x","v"],[v,sub(add(mul(C(-3),x),mul(C(-2),pow_(x,3))),v)],4,0),
 ("euler_top",["x","y","z"],[mul(y,z),mul(C(-2),mul(x,z)),mul(x,y)],2,2),
 ("cyclic_population",["x","y","z"],[mul(x,sub(y,z)),mul(y,sub(z,x)),mul(z,sub(x,y))],3,4),
 ("lorenz",["x","y","z"],[mul(C(10),sub(y,x)),sub(mul(x,sub(C(28),z)),y),sub(mul(x,y),mul(C("8/3"),z))],4,0),
 ("isotropic_2d",["x","y","u","v"],[u,v,neg(x),neg(y)],2,4),
 ("coupled_nonlinear",["x","y","u","v"],[u,v,sub(neg(x),mul(C(2),mul(x,pow_(y,2)))),sub(neg(y),mul(C(2),mul(pow_(x,2),y)))],4,1),
]
def main():
    rows=[]
    with tempfile.TemporaryDirectory() as out:
        for name,coords,field,degree,expected in cases:
            variables={k:[0,0,0] for k in coords}
            variables["w"]=[0,0,-1]
            task={"variables":variables,"coordinates":coords,"field":[mul(w,f) for f in field],"discovery_degree":degree,"target_dimension":[0,0,0]}
            r=run(task,out,30)
            assert r["search_complete_within_basis"],name
            assert len(r["invariant_candidates"])==expected,(name,r)
            assert r["cdcl_calls"]==0 and not r["claims"] and r["memory"]["write"]=="NOT_STORED"
            symbols=S.symbols(" ".join(coords))
            exprs=[sum(S.Rational(t["coefficient"])*S.prod(a**e for a,e in zip(symbols,t["powers"])) for t in c["terms"]) for c in r["invariant_candidates"]]
            rank=int(S.Matrix([[S.diff(e,a) for a in symbols] for e in exprs]).rank()) if exprs else 0
            rows.append({"case":name,"degree":degree,"nullity":len(exprs),"functional_rank":rank,"invariants":[str(e) for e in exprs],"elapsed_s":r["elapsed_s"]})
            print(json.dumps(rows[-1]),flush=True)
    print(json.dumps({"cases":len(rows),"passed":len(rows),"cdcl_calls":0,"scientific_scope":"bounded rational polynomial ODE"},indent=2))
if __name__=="__main__":main()
