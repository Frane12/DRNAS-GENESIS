#!/usr/bin/env python3
"""R3-COVER07: exact finite choice of Young/bootstrap parameters.
Native CORE decides admissibility and absence of a better *catalog* candidate.
No theorem claim from Boolean UNSAT; see the companion analytic derivation.
"""
import argparse, hashlib, itertools, json, subprocess, sys
from fractions import Fraction as Q
from math import ceil
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
SCOPE="R3_UNFORCED_SOLENOIDAL_SCHWARTZ_FOURIER_PACKET"
PARENT="e3b13cf48e41eb8833d2609df57be28b69bec35f"
GRID=((Q(1,4),Q(1,4)),(Q(1,4),Q(1,2)),(Q(1,8),Q(3,4)),
      (Q(1,16),Q(7,8)),(Q(1,32),Q(15,16)),(Q(1,64),Q(31,32)),
      (Q(1,128),Q(63,64)),(Q(1,256),Q(127,128)))

def dump(path,obj):
    path.write_text(json.dumps(obj,sort_keys=True,indent=2)+"\n")
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def bounds(nu,M,j):
    g=Q(1,2**j);d=g*g
    J=M*M*(1+d)**2/(2*nu)
    F=M*M*(1+d)*(4*g*(1+d)+3*d/g)/(2*nu)
    return F,J
def exponent(nu,M,a):
    # Uniform for gamma<=1/16, using ln2>2/3.
    return ceil(3*M*M*Q(257,256)**2/(4*nu*a))
def baseline(nu,M):
    k=exponent(nu,M,nu/4);eps=nu/(16*2**k)
    j=4
    while 5*M*M/(nu*2**j)>eps:j+=1
    return j,eps
def candidate(nu,M,i,fixed=None):
    b,a=(nu*z for z in GRID[i])
    k=exponent(nu,M,a)
    B=2**k;eps=b/(4*B)
    j=4 if fixed is None else fixed
    if fixed is None:
        while bounds(nu,M,j)[0]>eps:j+=1
    F,J=bounds(nu,M,j)
    margin=b-(eps+F)*B
    return dict(scope=SCOPE,nu=str(nu),M=str(M),index=i,b=str(b),a=str(a),
        gamma_power=j,delta_power=2*j,power=k,epsilon=str(eps),
        F=str(F),J=str(J),margin=str(margin),dissipation=str(nu-b-a),
        admissible=(margin>0 and nu-b-a>0))
def independently_recompute(row,nu,M,i,fixed=None):
    # Independent algebra: express F using gamma only and use cross-multiplied
    # comparisons for the integer exponent. Never trust a saved eligibility bit.
    if row["scope"]!=SCOPE or Q(row["nu"])!=nu or Q(row["M"])!=M or row["index"]!=i:
        raise ValueError("foreign input")
    j=row["gamma_power"]
    if type(j) is not int or not 4<=j<=10000 or row["delta_power"]!=2*j:
        raise ValueError("support")
    if fixed is not None and j!=fixed:raise ValueError("fixed support changed")
    b=Q(row["b"]);a=Q(row["a"]);eps=Q(row["epsilon"]);k=row["power"]
    if (b/nu,a/nu)!=GRID[i] or nu-b-a<=0:raise ValueError("catalog/dissipation")
    if type(k) is not int or not 0<=k<=10000:raise ValueError("exponent range")
    numerator=3*M*M*257**2
    denominator=4*nu*a*256**2
    if not (denominator*(k-1)<numerator<=denominator*k):raise ValueError("exponent")
    B=2**k
    if 4*B*eps!=b:raise ValueError("radius")
    q=2**j
    f=M*M*Q((q*q+1)*(7*q*q+4),2*q**5)/nu
    J=M*M*Q((q*q+1)**2,2*q**4)/nu
    if Q(row["F"])!=f or Q(row["J"])!=J or 3*J>2*a*k:
        raise ValueError("integral bound")
    if fixed is None:
        if f>eps:raise ValueError("support cap")
        if j>4:
            p=q//2
            old=M*M*Q((p*p+1)*(7*p*p+4),2*p**5)/nu
            if old<=eps:raise ValueError("nonminimal support exponent")
    m=b-B*(eps+f)
    if Q(row["margin"])!=m or Q(row["dissipation"])!=nu-b-a:
        raise ValueError("margin")
    if row["admissible"] is not (m>0):raise ValueError("eligibility bit")
    return m>0
def encode(n,eligible):
    # Exactly one catalog candidate, no inference outside the finite list.
    cs=[list(range(1,n+1))]
    cs.extend([-i,-j] for i,j in itertools.combinations(range(1,n+1),2))
    cs.extend([-i] for i in range(1,n+1) if i not in eligible)
    return ("p cnf %d %d\n"%(n,len(cs))+"".join(" ".join(map(str,c))+" 0\n" for c in cs))
def native(out,label,rows,eligible,expected):
    src=out/(label+".cnf");cert=out/(label+".cert")
    src.write_text(encode(len(rows),eligible))
    run=subprocess.run([sys.executable,str(ROOT/"runtime/core/run.py"),str(src),str(cert),
                        "--seconds","10","--audit-seconds","15"],text=True,capture_output=True,timeout=40)
    raw=json.loads(run.stdout);dump(out/(label+".solver.json"),raw)
    if run.returncode or raw.get("status")!=expected or not cert.is_file():
        raise RuntimeError(("native decision not established",label,raw))
    audit=subprocess.run([sys.executable,str(ROOT/"runtime/core/verify.py"),str(src),str(cert),
                          "10" if expected=="SAT" else "20","--seconds","15"],
                          text=True,capture_output=True,timeout=25)
    replay=json.loads(audit.stdout);dump(out/(label+".audit.json"),replay)
    if audit.returncode or replay.get("status")!=expected:raise RuntimeError("replay failed")
    if src.read_text()!=encode(len(rows),eligible):raise RuntimeError("CNF drift")
    receipt=dict(status=expected,cnf_sha256=sha(src),certificate_sha256=sha(cert),
        rows_sha256=sha(out/"candidates.json"),audit_sha256=sha(out/(label+".audit.json")))
    if expected=="SAT":
        selected=[int(v) for v in cert.read_text().split()[1:] if int(v)>0]
        if len(selected)!=1 or selected[0] not in eligible:raise RuntimeError("invalid candidate")
        receipt["selected"]=selected[0]
    return receipt
def run_case(out,nu,M,mode):
    out.mkdir(parents=True,exist_ok=False)
    oldj,oldeps=baseline(nu,M)
    fixed=oldj if mode=="fixed" else None
    rows=[candidate(nu,M,i,fixed) for i in range(len(GRID))]
    dump(out/"candidates.json",dict(parent=PARENT,scope=SCOPE,rows=rows))
    # Independently re-read every archived candidate before generating clauses.
    rows=json.loads((out/"candidates.json").read_text())["rows"]
    valid={i+1 for i,r in enumerate(rows) if independently_recompute(r,nu,M,i,fixed)}
    if not valid:raise RuntimeError("no valid candidates")
    score=lambda v:(Q(rows[v-1]["epsilon"]),-rows[v-1]["gamma_power"])
    # CORE picks an admissible candidate. NEMESIS repeatedly requests a
    # strictly better one; strict improvement implies termination on the finite
    # catalog. Every change needs a fresh audited native SAT decision.
    selected=native(out,"select",rows,valid,"SAT")
    chain=[selected]
    for step in range(len(rows)):
        index=selected["selected"]
        eligible={i for i in valid if score(i)>score(index)}
        if not eligible:
            better=native(out,"strictly_better",rows,eligible,"UNSAT")
            break
        selected=native(out,"improve_%02d"%step,rows,eligible,"SAT")
        chain.append(selected)
    else:
        raise RuntimeError("finite search did not terminate")
    index=selected["selected"];winner=rows[index-1]
    empty=native(out,"no_admissible_control",rows,set(),"UNSAT")
    # Refuse foreign scope, falsified margin and altered support metadata.
    for field,value in (("scope","T3"),("margin","999"),("delta_power",-1),("admissible",False)):
        bad=dict(winner,**{field:value})
        try: independently_recompute(bad,nu,M,index-1,fixed)
        except ValueError:pass
        else:raise RuntimeError("tamper accepted: "+field)
    # Strict equality at bootstrap boundary is not admitted.
    b=Q(winner["b"]);B=2**winner["power"];f=Q(winner["F"])
    equality=b/B-f
    if equality<0 or (equality+f)*B!=b:raise RuntimeError("boundary control")
    if (equality+f)*B<b:raise RuntimeError("strict boundary accepted")
    eps=Q(winner["epsilon"])
    assert eps>=oldeps
    result=dict(scope=SCOPE,nu=str(nu),M=str(M),mode=mode,old_gamma_power=oldj,
        gamma_power=winner["gamma_power"],old_epsilon=str(oldeps),epsilon=str(eps),
        radius_ratio=str(eps/oldeps),bootstrap_b=winner["b"],young_a=winner["a"],
        catalog_size=len(rows),admissible=len(valid),select=selected,selection_chain=chain,better=better,negative=empty,
        arithmetic_replay=True,foreign_scope_and_tamper_controls=4,
        universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    dump(out/"summary.json",result)
    print("NS_ORCH07_R3",json.dumps(result),flush=True)
    return result
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--mode",choices=("fixed","broaden"),required=True);a=p.parse_args()
    cases=[(1,1),(1,4),(1,8),(1,16),(2,8)]
    rows=[run_case(a.out/("case-%d"%i),Q(nu),Q(M),a.mode) for i,(nu,M) in enumerate(cases)]
    dump(a.out/"summary.json",dict(cases=rows,universal_regularity="UNKNOWN",
        registered_nhc_certificate=False,scope="finite parameter catalog and analytic sufficient inequality only"))
    print("NS_ORCH07_SUMMARY",json.dumps(dict(cases=len(rows),mode=a.mode,
        universal_regularity="UNKNOWN")),flush=True)
if __name__=="__main__":main()
