#!/usr/bin/env python3
"""Continuous rational linear theory lemmas, native CORE Boolean decision, exact audits.
All pointwise implications conditional on the documented Navier-Stokes reduction.
"""
import argparse,itertools,json,subprocess,sys,hashlib
from fractions import Fraction as F
from pathlib import Path
from ns_sat_dynamics03 import evaluate
ROOT=Path(__file__).resolve().parents[2]
NAMES=("a","g","b","q","p","e","nu")
# Row = (coefficients plus constant, strict): expression >= 0 or > 0.
def row(strict=False,**kw):
    return (tuple(F(kw.get(k,0)) for k in NAMES+("constant",)),strict)
def negate(r):
    a,s=r
    return (tuple(-x for x in a),not s)
ATOMS={
 "growth":row(True,q=1),
 "cap_covered":row(g=1,b=-1),
 "stretch_positive":row(True,a=1),
 "pressure_negative":row(True,p=-1),
 "energy_rising":row(True,e=1),
 "damping_nonnegative":row(g=1),
 "cap_below_nu":row(nu=1,b=-1),
 "stretch_covered":row(g=1,a=-1),
}
KEYS=list(ATOMS)
BASE=[row(b=1),row(b=1,a=-1),row(q=1,a=-1,g=1),row(q=-1,a=1,g=-1),
      row(e=-1),row(True,nu=1)]
def assumptions(scenario):
    if scenario=="general":return BASE
    if scenario=="spatial_maximum":return BASE+[row(g=1)]
    if scenario=="unit_shell":return BASE+[row(g=1,nu=-1),row(g=-1,nu=1),row(True,e=-1)]
    raise ValueError(scenario)
def combine(r,s,l,m):
    (a,sa,pa),(b,sb,pb)=r,s
    assert l>0 and m>0
    return (tuple(l*x+m*y for x,y in zip(a,b)),sa or sb,tuple(l*x+m*y for x,y in zip(pa,pb)))
def contradiction(r):
    a,s,_=r
    return not any(a[:-1]) and (a[-1]<0 or (a[-1]==0 and s))
def audit_proof(inputs,proof):
    a,s,w=proof
    assert len(inputs)==len(w) and all(x>=0 for x in w)
    expected=tuple(sum((c*inp[0][j] for c,inp in zip(w,inputs)),F(0)) for j in range(len(NAMES)+1))
    strict=any(c>0 and inp[1] for c,inp in zip(w,inputs))
    assert a==expected and s==strict and contradiction(proof)
def satisfies(inp,x):
    a,s=inp
    v=sum(c*y for c,y in zip(a,x))+a[-1]
    return v>0 if s else v>=0
def fm(inputs):
    # Fourier–Motzkin elimination; every negative result carries a
    # nonnegative rational combination of the original strict/weak rows.
    m=len(inputs);active=[(a,s,tuple(F(i==j) for j in range(m))) for i,(a,s) in enumerate(inputs)]
    history=[]
    for j in range(len(NAMES)+1):
        for r in active:
            if contradiction(r):
                audit_proof(inputs,r)
                return None,r
        if j==len(NAMES):break
        history.append(active)
        pos=[r for r in active if r[0][j]>0];neg=[r for r in active if r[0][j]<0]
        zz=[r for r in active if not r[0][j]]
        zz.extend(combine(p,n,-n[0][j],p[0][j]) for p in pos for n in neg)
        uniq={}
        for r in zz:
            a,s,w=r
            scale=next((abs(c) for c in a if c),F(1))
            aa=tuple(c/scale for c in a)
            rr=(aa,s,tuple(c/scale for c in w))
            if aa not in uniq or s:uniq[aa]=rr
        active=list(uniq.values())
    # Reverse elimination reconstructs a rational point; strict bounds
    # use a midpoint, or a point one unit inside an unbounded interval.
    x=[F(0)]*len(NAMES)
    for j in reversed(range(len(NAMES))):
        low=[];high=[]
        for a,s,w in history[j]:
            if not a[j]:continue
            rest=a[-1]+sum(a[k]*x[k] for k in range(j+1,len(NAMES)))
            bound=-rest/a[j]
            (low if a[j]>0 else high).append((bound,s))
        l=max((v for v,s in low),default=None);h=min((v for v,s in high),default=None)
        if l is not None and h is not None:
            assert l<=h
            if l==h:assert not any(v==l and s for v,s in low+high)
            x[j]=(l+h)/2
        elif l is not None:x[j]=l+1
        elif h is not None:x[j]=h-1
    assert all(satisfies(r,x) for r in inputs)
    return x,None

def compile_theory(scenario):
    base=assumptions(scenario);clauses={};models={}
    for bits in itertools.product((False,True),repeat=len(KEYS)):
        atoms=[ATOMS[k] if bit else negate(ATOMS[k]) for k,bit in zip(KEYS,bits)]
        inputs=base+atoms;x,proof=fm(inputs)
        if x is not None:models[bits]=x;continue
        a,strict,w=proof
        support=[i for i in range(len(KEYS)) if w[len(base)+i]>0]
        clause=tuple(-(i+1) if bits[i] else i+1 for i in support)
        # Reconstruct the certificate from only the assumptions in the clause.
        kept=list(range(len(base)))+[len(base)+i for i in support]
        audit_proof([inputs[i] for i in kept],(a,strict,tuple(w[i] for i in kept)))
        clauses.setdefault(clause,dict(clause=list(clause),weights=[str(w[i]) for i in kept],
           base_count=len(base),atom_indices=support,atom_values=[bits[i] for i in support],
           result=[str(t) for t in a],strict=strict))
    for bits in itertools.product((False,True),repeat=len(KEYS)):
        valid=all(any(bits[abs(l)-1]==(l>0) for l in c) for c in clauses)
        assert valid==(bits in models)
    return clauses,models

QUERIES=[
 ("general","cap_covered_growth",{"cap_covered":True,"growth":True}),
 ("general","stretch_covered_growth",{"stretch_covered":True,"growth":True}),
 ("general","negative_pressure_growth",{"pressure_negative":True,"growth":True}),
 ("general","energy_decay_growth",{"energy_rising":False,"growth":True}),
 ("general","cap_below_nu_growth",{"cap_below_nu":True,"growth":True}),
 ("general","no_positive_stretch_growth",{"stretch_positive":False,"growth":True}),
 ("spatial_maximum","max_no_positive_stretch_growth",{"stretch_positive":False,"growth":True}),
 ("spatial_maximum","max_cap_covered_growth",{"cap_covered":True,"growth":True}),
 ("spatial_maximum","max_pressure_negative_growth",{"pressure_negative":True,"growth":True}),
 ("spatial_maximum","max_negative_damping",{"damping_nonnegative":False}),
 ("unit_shell","unit_cap_below_nu_growth",{"cap_below_nu":True,"growth":True}),
 ("unit_shell","unit_negative_pressure_growth",{"pressure_negative":True,"growth":True}),
 ("unit_shell","unit_energy_growth",{"energy_rising":True}),
 ("unit_shell","unit_no_positive_stretch_growth",{"stretch_positive":False,"growth":True}),
]

def exact_physical_witness():
    # A previously independent exact initial jet, not an abstract SAT assignment.
    d=evaluate((0,1,-1,-2,2,-2),F(1))
    W=F(d["local_squared_omega_coeff"][0]);q=F(d["local_squared_omega_coeff"][1])/(2*W)
    p=F(d["pressure_contraction"])/W;e=F(d["energy_coeff"][1])
    # At origin the sine velocity vanishes, so Eulerian=material.
    # Unit shell gives g=nu. b=10 exceeds ||grad u||_F <= sum |coeff| = 8.
    point=[q+1,F(1),F(10),q,p,e,F(1)]
    assert W>0 and q>0 and p<0 and e<0 and all(satisfies(r,point) for r in assumptions("unit_shell"))
    return dict(v=d["v"],nu=d["nu"],W=str(W),point={k:str(x) for k,x in zip(NAMES,point)},scope="exact NS initial field at origin")

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);p.add_argument("--seconds",type=float,default=10)
    p.add_argument("--compile-only",action="store_true");a=p.parse_args()
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    tables={s:compile_theory(s) for s in ("general","spatial_maximum","unit_shell")}
    for s,(clauses,models) in tables.items():
        (out/(s+"_theory_lemmas.json")).write_text(json.dumps(list(clauses.values()),indent=2))
        print("NS05_THEORY",json.dumps(dict(scenario=s,lemmas=len(clauses),feasible_sign_patterns=len(models))),flush=True)
    physical=exact_physical_witness();print("NS05_PHYSICAL_WITNESS",json.dumps(physical),flush=True)
    results=[]
    for scenario,name,query in QUERIES:
        clauses,models=tables[scenario]
        cs=list(clauses)+[(KEYS.index(k)+1 if v else -(KEYS.index(k)+1),) for k,v in query.items()]
        valid=[x for bits,x in models.items() if all(bits[KEYS.index(k)]==v for k,v in query.items())]
        src=out/(name+".cnf");cert=out/(name+".cert")
        src.write_text("p cnf %d %d\n"%(len(KEYS),len(cs))+"".join(" ".join(map(str,c))+" 0\n" for c in cs))
        row=dict(scenario=scenario,query=name,assumptions=query,reference="SAT_RELAXATION" if valid else "UNSAT_REAL_THEORY",
          verdict="UNKNOWN",cnf_sha256=hashlib.sha256(src.read_bytes()).hexdigest())
        if not a.compile_only:
            r=subprocess.run([sys.executable,str(ROOT/"runtime/core/run.py"),str(src),str(cert),
             "--seconds",str(a.seconds),"--audit-seconds","15"],text=True,capture_output=True,timeout=a.seconds+25)
            try:z=json.loads(r.stdout)
            except ValueError:z={}
            st=z.get("status","UNKNOWN")
            row["core"]={k:z.get(k) for k in ("status","solve_s","audit_s","certificate")}
            if r.returncode==0 and st=="UNSAT":
                assert not valid;row["verdict"]="UNSAT_REAL_THEORY"
            elif r.returncode==0 and st=="SAT":
                t=cert.read_text().split();assert t[0]=="v"
                pos={int(k) for k in t[1:] if int(k)>0}
                bits=tuple(i+1 in pos for i in range(len(KEYS)));x=models[bits]
                assert all(satisfies(r,x) for r in assumptions(scenario))
                assert all(satisfies(ATOMS[k] if v else negate(ATOMS[k]),x) for k,v in query.items())
                row.update(verdict="SAT_RELAXATION",rational_witness={k:str(v) for k,v in zip(NAMES,x)})
            elif st not in ("UNKNOWN","TIMEOUT","AUDIT_LIMIT"):raise RuntimeError((name,st,r.stderr))
            if cert.exists():row["certificate_sha256"]=hashlib.sha256(cert.read_bytes()).hexdigest()
        results.append(row);print("NS05_ROW",json.dumps(row),flush=True)
    summary=dict(results=results,physical_witness=physical,universal_regularity="UNKNOWN",
        registered_nhc_certificate=False,scope="Continuous real linear consequences of pointwise NS inequalities; relaxation SAT is not PDE existence.")
    (out/"summary.json").write_text(json.dumps(summary,indent=2))
    print("NS05_SUMMARY",json.dumps({k:sum(r["verdict"]==k for r in results) for k in ("UNSAT_REAL_THEORY","SAT_RELAXATION","UNKNOWN")}),flush=True)
if __name__=="__main__":main()
