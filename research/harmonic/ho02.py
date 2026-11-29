#!/usr/bin/env python3
"""HO02: search common invariants under arbitrary quadratic evolution, then break them.
Symbolic checks are research-only; only native AR07 receipts have NHC proof status.
"""
import json
from pathlib import Path
import subprocess
import sys
import sympy as S
from itertools import product
ROOT=Path(__file__).resolve().parents[2]
OUT=Path(sys.argv[1]).resolve();OUT.mkdir(parents=True,exist_ok=True)
def save(name,obj):
    (OUT/name).write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False)+"\n")
def terms(p,X):return [[str(c),list(e)] for e,c in S.Poly(p,*X).terms() if c]
def lie(f,X,F):return S.expand(sum(S.diff(f,v)*b for v,b in zip(X,F)))
def discover(X,fields,mons):
    # Common nullspace: no assumption about time profile of the independent generators.
    rows=[]
    for F in fields:
        cols=[S.Poly(lie(a,X,F),*X).as_dict() for a in mons]
        keys=sorted(set().union(*(set(c) for c in cols)))
        rows.extend([[c.get(k,0) for c in cols] for k in keys])
    M=S.Matrix(rows) if rows else S.zeros(0,len(mons))
    basis=[S.factor(sum(a*b for a,b in zip(v,mons))) for v in M.nullspace()]
    assert all(lie(a,X,F)==0 for a in basis for F in fields)
    return basis,M.rank()
x,p,A,B,C,k,r=S.symbols("x p A B C k r",real=True)
X=(x,p,A,B,C)
# Arbitrary inverse mass r(t), spring coefficient k(t), both independently varying.
F=(r*p,-k*x,2*r*B,r*C-k*A,-2*k*B)
generators=[tuple(S.diff(f,r) for f in F),tuple(S.diff(f,k) for f in F)]
mons=[S.prod(v**e for v,e in zip(X,ex)) for ex in product(range(4),repeat=5) if 0<sum(ex)<=3]
basis,rank=discover(X,generators,mons)
assert any(S.expand(b-(A*p*p-2*B*p*x+C*x*x))==0 or S.expand(b+(A*p*p-2*B*p*x+C*x*x))==0 for b in basis)
I=A*p*p-2*B*p*x+C*x*x;D=A*C-B*B
kt=S.symbols("kdot",real=True)
I2=(C-k*A)*p*x+B*(k*x*x-p*p)
I2_rate=S.factor(lie(I2,X,tuple(f.subs(r,1) for f in F))+S.diff(I2,k)*kt)
assert I2_rate!=0
# Multimode quadratic Hamiltonian: arbitrary symmetric generator of H.
J=S.zeros(4);J[:2,2:]=S.eye(2);J[2:,:2]=-S.eye(2)
def symmetric(prefix):
    M=S.zeros(4)
    for i in range(4):
        for j in range(i,4):M[i,j]=M[j,i]=S.Symbol(f"{prefix}{i}{j}",real=True)
    return M
H=symmetric("h");Sigma=symmetric("s");z=S.Matrix(S.symbols("z0:4",real=True))
G=J*H;Sd=G*Sigma+Sigma*G.T
# Derivative of z^T J^T Sigma J z under zdot=Gz.
Q=J.T*Sigma*J
res=(z.T*(G.T*Q+J.T*Sd*J+Q*G)*z)[0].expand()
assert res==0
# Check invariants of J Sigma directly for two modes: trace powers 2 and 4.
JS=J*Sigma;JSd=J*Sd
spectral={str(n):S.expand(n*S.trace(JS**(n-1)*JSd)) for n in (2,4)}
assert all(v==0 for v in spectral.values())
# Quartic force: exact unclosed covariance moment equations.
g,M,N=S.symbols("g M N",real=True)
nonlinear=(r*p,-k*x-g*x**3,2*r*B,r*C-k*A-g*M,-2*k*B-2*g*N)
quartic_rate=S.factor(lie(I,X,nonlinear))
det_rate=S.factor(lie(D,X,nonlinear))
# Centered Gaussian quantum state A=C=1, B=0, hbar=1, independent classical x=p=1.
# M=Cov(X,X^3)=3; N=SymCov(P,X^3)=0. No closure assumed beyond the initial instant.
witness=S.simplify(quartic_rate.subs({r:1,k:1,g:1,A:1,B:0,C:1,x:1,p:1,M:3,N:0}))
assert witness!=0
# Mismatched spring coefficients even in quadratic systems.
kc,kq=S.symbols("k_classical k_quantum",real=True)
mismatch_rate=S.factor(lie(I,X,(p,-kc*x,2*B,C-kq*A,-2*kq*B)))
assert mismatch_rate!=0
symbolic={"classification":"SYMBOLIC_RESEARCH_ONLY_NOT_NHC","universal_time_dependent":{"degree_bound":3,"monomial_count":len(mons),"rank":rank,"basis":[str(b) for b in basis],"I_rate":str(lie(I,X,F)),"D_rate":str(lie(D,X,F)),"second_HO01_law_rate_mass1":str(I2_rate)},
"coupled_two_mode":{"general_symmetric_Hamiltonian":True,"mixed_quadratic_covariance_residual":str(res),"trace_power_residuals":{n:str(v) for n,v in spectral.items()}},
"quartic":{"force":"-k*x-g*x^3","M":"Cov(X,X^3)","N":"SymCov(P,X^3)","I_rate":str(quartic_rate),"D_rate":str(det_rate),"physical_initial_counterexample_I_rate":str(witness)},
"mismatched_spring":{"I_rate":str(mismatch_rate)},"novelty":"UNASSESSED"}
save("symbolic.json",symbolic);print(json.dumps(symbolic),flush=True)
# Native certified discovery on independent registered polynomial tasks.
y,q=S.symbols("y q",real=True);Z=(x,p,y,q)
cases=[("coupled_linear",Z,(p,-2*x+y,q,x-2*y),4),
       ("resonance_1_3_degree4",Z,(p,-x,3*q,-3*y),4),
       ("quartic_coupled",Z,(p,-2*x+y-x**3,q,x-2*y-y**3),4),
       ("anisotropic",Z,(p,-x,q,-2*y),4)]
results=[]
for name,V,Fv,d in cases:
    task={"kind":"genesis","engine":"ar_dynamics","task":{"kind":"invariants","variables":[str(v) for v in V],"field":[terms(f,V) for f in Fv],"max_degree":d}}
    req={"schema_version":"1.0","action":"execute","user_message":"HO02 "+name,"summary":"Discover exact invariant basis.","assumptions":["Dimensionless model."],"task":task}
    path=OUT/(name+"_input.json");save(path.name,req)
    try:
        proc=subprocess.run([sys.executable,str(ROOT/"drnas.py"),"--file",str(path),"--out",str(OUT/name),"--seconds","60"],cwd=ROOT,capture_output=True,text=True,timeout=75)
        (OUT/(name+"_stderr.log")).write_text(proc.stderr)
        result=json.loads(proc.stdout);save(name+"_result.json",result)
        claims=result.get("claims",[])
        row={"name":name,"verdict":result.get("verdict"),"job_state":result.get("job_state"),"reason":result.get("reason"),"claims":[{"claim":c.get("claim"),"details":c.get("details"),"certificate_sha256":c.get("certificate_sha256")} for c in claims]}
    except (ValueError,OSError,subprocess.TimeoutExpired) as e:row={"name":name,"job_state":"FAILED","reason":str(e),"claims":[]}
    results.append(row);print(json.dumps(row),flush=True)
save("campaign.json",{"symbolic":symbolic,"native":results})
