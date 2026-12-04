#!/usr/bin/env python3
"""HO03: exact first-order obstruction and constructive nonlinear survivors.
Weyl-symbol algebra is research-only; registered classical AR07 checks are separate.
"""
import json
from itertools import product
from math import factorial
from pathlib import Path
import subprocess
import sys
import sympy as s
ROOT=Path(__file__).resolve().parents[2]
OUT=Path(sys.argv[1]).resolve();OUT.mkdir(parents=True,exist_ok=True)
def save(name,obj):
    (OUT/name).write_text(json.dumps(obj,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
x,p,X,P=s.symbols("x p X P",real=True)
z=(x,p,X,P);h,g=s.symbols("hbar g",real=True)
F0=(p,-x,P,-X)
def L0(f):return s.expand(sum(s.diff(f,a)*b for a,b in zip(z,F0)))
def L1(f):return s.expand(-x**3*s.diff(f,p)-X**3*s.diff(f,P)+h**2*X*s.diff(f,P,3)/4)
def monomials(d):
    return [s.prod(a**b for a,b in zip(z,e)) for e in product(range(d+1),repeat=4) if sum(e)==d]
def matrix(cols):
    D=[s.Poly(c,*z).as_dict() for c in cols]
    keys=sorted(set().union(*(set(d) for d in D)))
    return s.Matrix([[d.get(k,0) for d in D] for k in keys]) if keys else s.zeros(0,len(cols))
def basis(m,ker):return [s.factor(sum(a*b for a,b in zip(m,v))) for v in ker]
c,t=s.symbols("c t",real=True)
rot={x:x*c+p*t,p:p*c-x*t,X:X*c+P*t,P:P*c-X*t}
def average(f):
    result=0
    for (a,b),coef in s.Poly(f.subs(rot,simultaneous=True),c,t).terms():
        if a%2==b%2==0:
            i,j=a//2,b//2
            result+=coef*s.Rational(factorial(2*i)*factorial(2*j),4**(i+j)*factorial(i)*factorial(j)*factorial(i+j))
    return s.expand(result)
m=monomials(4);B=basis(m,matrix([L0(a) for a in m]).nullspace())
assert len(B)==9 and all(L0(b)==0 for b in B)
obstructions=[average(L1(b)) for b in B]
A=matrix(obstructions);survivors=basis(B,A.nullspace())
assert len(survivors)==3 and all(average(L1(b))==0 for b in survivors)
# Independently solve for correction using the full degree-six and degree-two spaces.
M=monomials(6)+monomials(2)
def solve_correction(b):
    cols=[L0(a) for a in M];rhs=-L1(b)
    pol=[s.Poly(v,*z).as_dict() for v in cols+[rhs]]
    keys=sorted(set().union(*(set(v) for v in pol)))
    mat=s.Matrix([[v.get(k,0) for v in pol[:-1]] for k in keys]);r=s.Matrix([pol[-1].get(k,0) for k in keys])
    sol,free=mat.gauss_jordan_solve(r)
    corr=s.expand(sum(v*a for v,a in zip(sol.subs({x:0 for x in free}),M)))
    assert L0(corr)+L1(b)==0
    return s.factor(corr)
corrections=[{"leading":str(b),"first_correction":str(solve_correction(b))} for b in survivors]
K=(x*P-p*X)**2
ob=s.factor(average(L1(K)))
assert ob.subs({x:1,p:0,X:1,P:1})==-s.Rational(3,4)
# Physical centered Gaussian Wigner state: A=1,C=2,B=1/2, hbar=1.
# E[XP]=B, E[X^3 P]=3AB, E[XP^3]=3BC by Wick's identity.
gaussian_witness=s.Rational(3,4)*(s.Rational(1,2)-3*s.Rational(1,2)-6*s.Rational(1,2))
assert gaussian_witness==-3
# Exact nonlinear completions are products of conserved energies.
Ec=p*p+x*x+g*x**4/2;Eq=P*P+X*X+g*X**4/2
exact=[Ec**2,Ec*Eq,Eq**2-h*h-3*g*h*h*X*X]
assert all(s.expand(L0(f)+g*L1(f))==0 for f in exact)
symbolic={"classification":"SYMBOLIC_RESEARCH_ONLY_NOT_NHC",
          "model":"independent classical and quantum Weyl quartic oscillators, parity-centered quantum states for HO01 covariance interpretation",
          "hamiltonian":"(p^2+x^2)/2+g*x^4/4, same for quantum pair",
          "generator":"L0+g*(-x^3*d_p-X^3*d_P+hbar^2*X*d_P^3/4)",
          "leading_degree":4,"leading_dimension":len(B),"obstruction_rank":A.rank(),
          "survivor_dimension":len(survivors),"survivors":[str(b) for b in survivors],
          "corrections":corrections,"mixed_K":str(K),"period_average_obstruction":str(ob),
          "phase_space_witness":"-3/4","physical_gaussian_witness":str(gaussian_witness),
          "exact_energy_completions":[str(s.expand(f)) for f in exact],
          "scope":"No universal single-valued time-independent first-order correction of K over full phase space; periodic orbit obstruction. Does not exclude restricted resonances, time-dependent secular corrections, nonperturbative or other nonlocal invariants.",
          "novelty":"UNASSESSED"}
save("symbolic.json",symbolic);print(json.dumps(symbolic),flush=True)
results=[]
for label,gval in [("harmonic",0),("quartic",1),("weak_quartic",s.Rational(1,8))]:
    field=(p,-x-gval*x**3,P,-X-gval*X**3)
    task={"kind":"genesis","engine":"ar_dynamics","task":{"kind":"invariants","variables":["x","p","X","P"],
          "field":[[[str(c),list(e)] for e,c in s.Poly(f,*z).terms() if c] for f in field],"max_degree":4}}
    req={"schema_version":"1.0","action":"execute","user_message":"HO03 "+label,"summary":"Classical comparison; no candidate supplied.","assumptions":["Two independent dimensionless classical oscillators."],"task":task}
    name=label+"_input.json";save(name,req)
    try:
        proc=subprocess.run([sys.executable,str(ROOT/"drnas.py"),"--file",str(OUT/name),"--out",str(OUT/label),"--seconds","60"],cwd=ROOT,capture_output=True,text=True,timeout=75)
        (OUT/(label+"_stderr.log")).write_text(proc.stderr)
        r=json.loads(proc.stdout);save(label+"_result.json",r)
        row={"name":label,"verdict":r.get("verdict"),"job_state":r.get("job_state"),"claims":[{"claim":c.get("claim"),"details":c.get("details"),"certificate_sha256":c.get("certificate_sha256")} for c in r.get("claims",[])]}
    except (ValueError,OSError,subprocess.TimeoutExpired) as e:row={"name":label,"job_state":"FAILED","reason":str(e),"claims":[]}
    results.append(row);print(json.dumps(row),flush=True)
save("campaign.json",{"symbolic":symbolic,"native":results})
