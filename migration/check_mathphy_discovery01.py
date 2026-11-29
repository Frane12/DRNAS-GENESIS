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

def adaptive_campaign():
    # Binet orbit equation in normalized inverse-radius/angle coordinates:
    # x'' + x = 1. w is a constant time-scale conversion.
    # Euler triad k=(1,0), p=(1,1), q=(-2,-1); squared lengths 1,2,5.
    # The inviscid real-mode Galerkin triad uses scaled couplings 3,-8,5.
    triad=[mul(C(3),mul(y,z)),mul(C(-8),mul(x,z)),mul(C(5),mul(x,y))]
    damped=[sub(f,mul(C(k),q)) for f,k,q in zip(triad,(1,2,5),(x,y,z))]
    scenarios=[
        ("binet_orbit",["x","v"],[v,sub(C(1),x)],1,2),
        ("euler_fourier_triad",["x","y","z"],triad,2,5),
        ("viscous_fourier_triad",["x","y","z"],damped,0,0),
        ("cyclic_population",["x","y","z"],[mul(x,sub(y,z)),mul(y,sub(z,x)),mul(z,sub(x,y))],2,6),
    ]
    with tempfile.TemporaryDirectory() as out:
        for name,coords,field,expected_g,expected_n in scenarios:
            task={"variables":dict({k:[0,0,0] for k in coords},w=[0,0,-1]),"coordinates":coords,"field":[mul(w,f) for f in field],"discovery_degree":4,"discovery_adaptive":True,"target_dimension":[0,0,0]}
            r=run(task,out,30)
            assert r["search_complete_within_basis"],(name,r)
            assert len(r["working_memory_generators"])==expected_g,(name,r)
            assert len(r["invariant_candidates"])==expected_n,(name,r)
            assert r["cdcl_calls"]==0 and not r["claims"] and r["memory"]["write"]=="NOT_STORED"
            print(json.dumps({"adaptive_case":name,"generators":[c["expression"] for c in r["working_memory_generators"]],"rounds":r["adaptive_rounds"],"nullity":expected_n,"elapsed_s":r["elapsed_s"]}),flush=True)
    print(json.dumps({"adaptive_cases":len(scenarios),"passed":len(scenarios)}))

if __name__=="__main__":
    main()
    adaptive_campaign()
