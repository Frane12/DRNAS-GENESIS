#!/usr/bin/env python3
"""Regression check of the NS-GRAV-01 typed input; not a registered NHC proof."""
import json
from pathlib import Path
import sys
import sympy as S

here = Path(__file__).resolve().parent
root = here.parents[1]
sys.dont_write_bytecode = True
sys.path.insert(0, str(root / "runtime" / "core"))
from integration.symbolic_research import Engine

proposal = json.loads((here / "portfolio.json").read_text())
task = proposal["task"]["tasks"][0]["task"]
engine = Engine(task["variables"])
x,y,z,s,w,b,nu = (engine.vars[k][0] for k in ("x","y","z","s","w","b","nu"))
zero = S.zeros(3,1)
expected = [
    (S.Integer(0), (0,0,-1)),
    (S.Matrix([0,0,2*w]), (0,0,-1)),
    (zero, (-1,0,-1)),
    (-b*S.Matrix([x,y,z]), (1,0,-2)),
    (zero, (0,0,-2)),
    (3*b, (0,0,-2)),
    (b*S.eye(3), (0,0,-2)),
    (S.Matrix([(s*s-w*w)*x-2*s*w*y,2*s*w*x+(s*s-w*w)*y,4*s*s*z]), (1,0,-2)),
    (S.Matrix([-2*s*w*y,2*s*w*x,0]), (1,0,-2)),
    (zero, (1,0,-2)),
    (S.Matrix([0,0,4*s*w]), (0,0,-2)),
]
def require(condition, message):
    if not condition:
        raise SystemExit(message)
require(len(task["expressions"]) == len(expected), "unexpected expression count")
for i, (ast, (want, dim)) in enumerate(zip(task["expressions"], expected),1):
    engine.nodes = 0
    got, units = engine.parse(ast)
    diff = got-want
    equal = all(S.expand(v)==0 for v in diff) if isinstance(diff,S.MatrixBase) else S.expand(diff)==0
    require(equal and units == dim+(0,)*4, f"expression {i} failed: {got}, {units}")
def matrix(problem):
    field = problem["problem"]["task"]["field"]
    rows = [[S.Integer(0),S.Integer(0)] for _ in range(2)]
    for i,terms in enumerate(field):
        for c,e in terms:
            require(e in ([1,0],[0,1]), "not a linear mode")
            rows[i][e.index(1)] += S.Rational(c)
    return S.Matrix(rows)
A,B,C = (matrix(t) for t in proposal["task"]["tasks"][2:])
P = S.Matrix([[S.Rational(3,2),S.Rational(1,2)],[S.Rational(1,2),1]])
require(P[0,0]>0 and P.det()>0 and A.T*P+P*A==-S.eye(2), "stable Lyapunov control failed")
require(B.eigenvals()=={S.Integer(1):1,S.Integer(-2):1}, "unstable control failed")
require(C.eigenvals()=={S.Integer(0):1,S.Integer(-1):1}, "critical control failed")
print(json.dumps({"local_symbolic_regression":"PASS","typed_expressions":len(expected),"ode_controls":3,"registered_nhc_certificate":False,"physical_validation":False}))
