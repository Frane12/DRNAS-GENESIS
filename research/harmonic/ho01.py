#!/usr/bin/env python3
"""Harmonic oscillator discovery campaign; native NHC and independent symbolic audit."""
import json
from pathlib import Path
import subprocess
import sys
import sympy as S
from itertools import product
ROOT=Path(__file__).resolve().parents[2]
OUT=Path(sys.argv[1]).resolve();OUT.mkdir(parents=True,exist_ok=True)
def write(name,obj):
    (OUT/name).write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False)+"\n")
def polynomial(p,X):
    return [[str(c),list(e)] for e,c in S.Poly(p,*X).terms() if c]
def task(X,F,d):
    return {"kind":"genesis","engine":"ar_dynamics","task":{"kind":"invariants",
            "variables":[str(x) for x in X],"field":[polynomial(f,X) for f in F],"max_degree":d}}
x,p,y,q,A,B,C=S.symbols("x p y q A B C",real=True)
cases=[
    ("classical",task((x,p),(p,-4*x),6)),
    ("covariance",task((A,B,C),(2*B,C-4*A,-8*B),4)),
    ("resonance_1_1",task((x,p,y,q),(p,-x,q,-y),3)),
    ("resonance_1_2",task((x,p,y,q),(p,-x,2*q,-2*y),3)),
    ("detuned_1_3",task((x,p,y,q),(p,-x,3*q,-3*y),3)),
    ("anharmonic",task((x,p),(p,-x-x**3),6)),
]
results=[]
for name,t in cases:
    proposal={"schema_version":"1.0","action":"execute","user_message":"HO01 "+name,
              "summary":"Discover invariant basis without supplying candidate laws.",
              "assumptions":["Exact dimensionless canonical coordinates."],"task":t}
    write(name+"_input.json",proposal)
    try:
        proc=subprocess.run([sys.executable,str(ROOT/"drnas.py"),"--file",str(OUT/(name+"_input.json")),
                "--out",str(OUT/name),"--seconds","45"],cwd=ROOT,capture_output=True,text=True,timeout=60)
        (OUT/(name+"_stderr.log")).write_text(proc.stderr)
        r=json.loads(proc.stdout);write(name+"_result.json",r)
        row={"name":name,"job_state":r.get("job_state"),"verdict":r.get("verdict"),
             "reason":r.get("reason"),"claims":r.get("claims",[])}
    except (ValueError,OSError,subprocess.TimeoutExpired) as e:
        row={"name":name,"job_state":"FAILED","reason":str(e),"claims":[]}
    results.append(row);print(json.dumps(row,ensure_ascii=False),flush=True)

# Independent symbolic derivations with parameters, not submitted as NHC certificates.
t,m,w,h=S.symbols("t m omega hbar",positive=True)
f=S.Function("x")(t);L=m*S.diff(f,t)**2/2-m*w**2*f**2/2
EL=S.simplify(S.diff(S.diff(L,S.diff(f,t)),t)-S.diff(L,f))
z=S.symbols("z",real=True);psi=S.Function("psi")(z)
def H(g):return -h**2*S.diff(g,z,2)/(2*m)+m*w**2*z**2*g/2
def lowering(g):return (m*w*z*g+h*S.diff(g,z))/S.sqrt(2*m*h*w)
def raising(g):return (m*w*z*g-h*S.diff(g,z))/S.sqrt(2*m*h*w)
comm=S.simplify(lowering(raising(psi))-raising(lowering(psi))-psi)
factor=S.simplify(H(psi)-h*w*(raising(lowering(psi))+psi/2))
ground=S.exp(-m*w*z*z/(2*h))
ground_res=S.simplify(H(ground)-h*w*ground/2)
assert comm==factor==ground_res==0
# Quantum moments: Heisenberg commutators on arbitrary smooth test function.
def P(g):return -S.I*h*S.diff(g,z)
def X(g):return z*g
def XP(g):return (X(P(g))+P(X(g)))/2
def heis(op):return S.I/h*(H(op(psi))-op(H(psi)))
assert S.simplify(heis(X)-P(psi)/m)==0
assert S.simplify(heis(P)+m*w**2*X(psi))==0
assert S.simplify(heis(lambda g:X(X(g)))-2*XP(psi)/m)==0
assert S.simplify(heis(XP)-P(P(psi))/m+m*w**2*X(X(psi)))==0
assert S.simplify(heis(lambda g:P(P(g)))+2*m*w**2*XP(psi))==0
# Search coefficient nullspace, then independently differentiate every candidate.
def discover(X,F,d):
    mons=[S.prod(v**i for v,i in zip(X,e)) for e in product(range(d+1),repeat=len(X)) if 0<sum(e)<=d]
    lie=lambda a:S.expand(sum(S.diff(a,v)*b for v,b in zip(X,F)))
    cols=[S.Poly(lie(a),*X).as_dict() for a in mons]
    keys=sorted(set().union(*(set(c) for c in cols)))
    mat=S.Matrix([[c.get(k,0) for c in cols] for k in keys]) if keys else S.zeros(0,len(mons))
    basis=[S.factor(sum(a*b for a,b in zip(v,mons))) for v in mat.nullspace()]
    assert all(lie(a)==0 for a in basis)
    return {"degree":d,"dimension":len(basis),"basis":[str(a) for a in basis],"rank":mat.rank()}
searches={"covariance":discover((A,B,C),(2*B,C-4*A,-8*B),2),
          "resonant":discover((x,p,y,q),(p,-x,2*q,-2*y),3),
          "detuned":discover((x,p,y,q),(p,-x,3*q,-3*y),3),
          "mixed_classical_quantum":discover((x,p,A,B,C),(p,-4*x,2*B,C-4*A,-8*B),3)}
# Explicit negative control: a resonance law must fail after detuning.
resonance=S.re((x+S.I*p)**2*(y-S.I*q)).expand()
d_res=S.expand(sum(S.diff(resonance,v)*b for v,b in zip((x,p,y,q),(p,-x,q*2,-y*2))))
d_det=S.expand(sum(S.diff(resonance,v)*b for v,b in zip((x,p,y,q),(p,-x,q*3,-y*3))))
assert d_res==0 and d_det!=0
symbolic={"classification":"INDEPENDENT_SYMBOLIC_CHECK_NOT_NHC",
    "classical_EL":str(EL),"ladder_commutator_residual":str(comm),
    "hamiltonian_factorization_residual":str(factor),"ground_state_residual":str(ground_res),
    "heisenberg_moments":"5 exact identities checked","searches":searches,
    "detuning_control":{"candidate":str(resonance),"resonant_derivative":str(d_res),"detuned_derivative":str(d_det)},
    "novelty":"UNASSESSED; known harmonic and resonant structures are calibration, not discoveries in literature"}
write("symbolic.json",symbolic);write("campaign.json",{"core_results":results,"symbolic":symbolic})
print(json.dumps(symbolic,ensure_ascii=False),flush=True)
