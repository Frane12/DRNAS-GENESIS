#!/usr/bin/env python3
"""HO04: secular corrections, rational laws, and exact Weyl operator algebra.
Symbolic research only except separately returned native AR07 certificates.
"""
import json
from itertools import product,combinations
from math import factorial
from pathlib import Path
import subprocess
import sys
import sympy as s
ROOT=Path(__file__).resolve().parents[2]
OUT=Path(sys.argv[1]).resolve();OUT.mkdir(parents=True,exist_ok=True)
def save(name,obj):
    (OUT/name).write_text(json.dumps(obj,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
x,p,X,P,t,h,g=s.symbols('x p X P t hbar g',real=True)
z=(x,p,X,P)
def L0(f):return s.expand(p*s.diff(f,x)-x*s.diff(f,p)+P*s.diff(f,X)-X*s.diff(f,P))
def L1(f):return s.expand(-x**3*s.diff(f,p)-X**3*s.diff(f,P)+h*h*X*s.diff(f,P,3)/4)
def L(f):return s.expand(L0(f)+g*L1(f))
K=(x*P-p*X)**2
R=L1(K)
c,b=s.symbols('c b',real=True)
rot={x:x*c+p*b,p:p*c-x*b,X:X*c+P*b,P:P*c-X*b}
Q=0
for (i,j),v in s.Poly(R.subs(rot,simultaneous=True),c,b).terms():
    if i%2==j%2==0:
        a,d=i//2,j//2
        Q+=v*s.Rational(factorial(2*a)*factorial(2*d),4**(a+d)*factorial(a)*factorial(d)*factorial(a+d))
Q=s.expand(Q)
assert L0(Q)==0
M=[s.prod(v**i for v,i in zip(z,e)) for e in product(range(7),repeat=4) if sum(e)==6]
pol=[s.Poly(L0(a),*z).as_dict() for a in M]
rhs=s.Poly(Q-R,*z).as_dict()
keys=sorted(set().union(*(set(v) for v in pol),set(rhs)))
mat=s.Matrix([[v.get(k,0) for v in pol] for k in keys])
rv=s.Matrix([rhs.get(k,0) for k in keys])
sol,free=mat.gauss_jordan_solve(rv)
U=s.expand(sum(a*b for a,b in zip(M,sol.subs(dict.fromkeys(free,0)))))
I1=U-t*Q
assert s.expand(s.diff(I1,t)+L0(I1)+R)==0
I=K+g*I1
res=s.expand(s.diff(I,t)+L(I))
assert s.expand(res-g*g*L1(I1))==0
assert res!=0
# Exact obstruction to any smooth, single-valued time-independent correction
# on the full unperturbed orbit, including rational functions without poles.
witness=Q.subs({x:1,p:0,X:1,P:1})
assert witness==-s.Rational(3,4)
# Operator multiplication is not pointwise multiplication of Weyl symbols.
H=(P**2+X**2)/2+g*X**4/4
def star(a,b):
    nmax=s.Poly(a,X,P).total_degree()+s.Poly(b,X,P).total_degree()
    return s.expand(sum((s.I*h/2)**n/s.factorial(n)*sum((-1)**j*s.binomial(n,j)*s.diff(a,X,n-j,P,j)*s.diff(b,X,j,P,n-j) for j in range(n+1)) for n in range(nmax+1)))
powers=[H]
for j in range(2,4):powers.append(star(powers[-1],H))
for f in powers:
    assert s.expand(star(H,f)-star(f,H))==0 and L(f)==0
# Construct rational conservation laws from exactly conserved scalar expectations.
# A ratio of expectations is NOT the expectation of a Weyl-symbol quotient.
Ec=(p*p+x*x)/2+g*x**4/4
assert L(Ec)==0
e0,e1,e2,e3=s.symbols("Ec Q1 Q2 Q3",real=True)
scalar=(e0,e1,e2,e3)
rational=[]
for a,b in combinations(scalar,2):
    rational.append({"expression":str(a/b),"condition":str(b)+" != 0","classification":"DERIVED_FROM_ENERGY_INVARIANTS"})
# Candidate normalization does not eliminate the resonant obstruction.
N=(p*p+x*x)*(P*P+X*X)
assert L0(N)==0
normalized_obstruction=s.factor(Q/N)
assert normalized_obstruction.subs({x:1,p:0,X:1,P:1})==-s.Rational(3,8)
symbolic={"classification":"SYMBOLIC_RESEARCH_ONLY_NOT_NHC",
 "correction":{"leading":str(K),"period_average":str(s.factor(Q)),"periodic_part":str(s.factor(U)),
    "first_order":str(s.factor(I1)),"first_order_residual":"0",
    "remaining_residual":str(s.factor(res)),"residual_order":2,
    "scope":"Formal first-order identity; secular term grows with time; no all-time error estimate."},
 "obstruction":{"witness":str(witness),"normalized_witness":"-3/8","scope":"No smooth single-valued time-independent first-order correction on the full closed orbit; rational poles are not allowed on it."},
 "weyl":{"H":str(H),"star_powers":[{"power":i,"symbol":str(f),"ordinary_power_correction":str(s.factor(f-H**i)),"commutator_residual":"0"} for i,f in enumerate(powers,1)]},
 "rational_laws":rational,"novelty":"UNASSESSED"}
save("symbolic.json",symbolic);print(json.dumps(symbolic),flush=True)
# Existing registered CORE searches, independently NHC-checked.
results=[]
for label,F in [
    ("quartic",(p,-x-x**3,P,-X-X**3)),
    ("coupled_quartic",(p,-2*x+X-x**3,P,x-2*X-X**3)),
    ("resonant",(p,-x,2*P,-2*X))]:
    task={"kind":"genesis","engine":"ar_dynamics","task":{"kind":"invariants","variables":["x","p","X","P"],
        "field":[[[str(c),list(e)] for e,c in s.Poly(f,*z).terms() if c] for f in F],"max_degree":4}}
    req={"schema_version":"1.0","action":"execute","user_message":"HO04 "+label,"summary":"Native polynomial and rational invariant search","assumptions":["Dimensionless classical comparison."],"task":task}
    name=label+"_input.json";save(name,req)
    try:
        proc=subprocess.run([sys.executable,str(ROOT/"drnas.py"),"--file",str(OUT/name),"--out",str(OUT/label),"--seconds","60"],cwd=ROOT,capture_output=True,text=True,timeout=75)
        (OUT/(label+"_stderr.log")).write_text(proc.stderr)
        r=json.loads(proc.stdout);save(label+"_result.json",r)
        row={"name":label,"verdict":r.get("verdict"),"job_state":r.get("job_state"),"claims":[{"claim":c.get("claim"),"details":c.get("details"),"certificate_sha256":c.get("certificate_sha256")} for c in r.get("claims",[])]}
    except (ValueError,OSError,subprocess.TimeoutExpired) as e:row={"name":label,"job_state":"FAILED","reason":str(e),"claims":[]}
    results.append(row);print(json.dumps(row),flush=True)
save("campaign.json",{"symbolic":symbolic,"native":results})
