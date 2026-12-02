#!/usr/bin/env python3
"""Native SAT/UNSAT entailment gate for typed NS relations.
The only accepted theory inputs in this version are source-defined rational rows.
FM kernel from ORCH02; separate rational proof recomputation plus native CORE audit.
No arbitrary external assertion, no numerical evidence promoted to a theorem.
"""
import argparse,json,hashlib,subprocess,sys
from fractions import Fraction as F
from pathlib import Path
from dataclasses import dataclass
ROOT=Path(__file__).resolve().parents[2]
NAMES=("s","h","z","e","I","V","P","N","net","DH","ELT","DL","EHT")
def row(strict=False,**kw):
    return (tuple(F(kw.get(k,0)) for k in NAMES+("constant",)),strict)
def negate(r):
    a,s=r
    return (tuple(-x for x in a),not s)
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




def eq(**kw):
    r=row(**kw)
    return [r,(tuple(-x for x in r[0]),False)]
def dump(p,data):
    p.write_text(json.dumps(data,indent=2,sort_keys=True)+"\n")
def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
@dataclass(frozen=True)
class Fact:
    scope:str
    source:str
    rows:tuple
    evidence:str="ANALYTIC_EXACT"
POS="T3_2PI_MEAN_ZERO_NU1_TWO_SHELL_POSITIVE_SCALE_T0"
NEG="T3_2PI_MEAN_ZERO_NU1_TWO_SHELL_NEGATIVE_SCALE_T0"
ZERO_SCOPE="T3_2PI_MEAN_ZERO_NU1_ZERO_DATA_T0"
INTERVAL="T3_2PI_MEAN_ZERO_NU1_UNIT_LOW_SMOOTH_INTERVAL_BASELINE"
R3="R3_UNFORCED_SMOOTH_INTERVAL"
# All variables are dimensionless in the fixed normalization. s is amplitude;
# h,z,e are energy derivatives divided by s^2, only for nonzero s.
# I=integral E; V=integral |F_H|; P,N=integrals of positive/negative F_H;
# net=P-N; DH,DL integrated dissipations; ELT,EHT final band energies.
# For baseline initial data E0=641/4, EL0=513/4, EH0=32.
# Exact ORCH03 initial rates: EH'=1024*s^3-128*s^2;
# Z'=1024*s^3-(1025/2)*s^2; E'=-(769/2)*s^2.
# They follow from cubic advection and quadratic dissipation, not curve fitting.
def facts_for(scope):
    if scope in (POS,NEG):
        return [
          Fact(scope,"scaled_initial_domain",(row(True,s=1 if scope==POS else -1),)),
          Fact(scope,"ORCH03_exact_rates",tuple(eq(h=1,s=-1024,constant=128)+
            eq(z=1,s=-1024,constant=F(1025,2))+eq(e=1,constant=F(769,2))))]
    if scope==INTERVAL:
        # Fixed low-band |k|^2=1, entire complementary high band.
        # Parseval/Cauchy-Schwarz: ||grad u_L||_infty <= sqrt(6)||u_L||_2.
        # ||u||_2 <= A=18, sqrt(6)<5/2.
        # Integration by parts: |F_H| <= ||grad u_L||_infty ||u||_2^2 <=90 E.
        # Mean zero Poincare and energy identity: I <= E0/2=641/8.
        # Hence V<=90 I<=28845/4. These are bounds on each existing smooth interval,
        # not a proof of extending that interval or bounds uniform in cutoff.
        assert 6<=F(25,4) and 2*F(641,4)<=18**2
        return [
          Fact(scope,"energy_Poincare",(row(I=1),row(I=-1,constant=F(641,8)))),
          Fact(scope,"finite_band_projection_Cauchy_Schwarz",(row(V=-1,I=90),)),
          Fact(scope,"signed_absolute_transfer",tuple(eq(V=1,P=-1,N=-1)+eq(net=1,P=-1,N=1)+[row(P=1),row(N=1)])),
          Fact(scope,"exact_band_balances",tuple(eq(EHT=1,net=-1,DH=1,constant=-32)+
            eq(ELT=1,net=1,DL=1,constant=-F(513,4))+
            [row(DH=1),row(DL=1),row(ELT=1),row(EHT=1)]))]
    if scope==ZERO_SCOPE:
        # h,z,e here denote actual, unnormalized rates at zero only.
        return [Fact(scope,"zero_initial_field",tuple(eq(s=1)+eq(h=1)+eq(z=1)+eq(e=1)))]
    raise ValueError("unregistered scope")
def collect(scope,facts):
    if any(f.scope!=scope or f.evidence!="ANALYTIC_EXACT" for f in facts):
        raise ValueError("scope/evidence mismatch; communication blocked")
    # Reject foreign or changed statements, not merely a matching source label.
    allowed=facts_for(scope)
    if any(f not in allowed for f in facts):
        raise ValueError("unregistered relation; communication blocked")
    if len(set(facts))!=len(facts):
        raise ValueError("duplicate fact")
    return [r for f in facts for r in f.rows]
def separate_audit(inputs,theory):
    # Reconstruct the entire contradiction from the original rows and rational
    # nonnegative weights. Do not call FM or its proof builder.
    if theory["kind"]=="UNSAT":
        w=[F(v) for v in theory["weights"]]
        if len(w)!=len(inputs) or any(v<0 for v in w): raise ValueError("weights")
        result=[sum((w[i]*inputs[i][0][j] for i in range(len(w))),F(0)) for j in range(len(NAMES)+1)]
        strict=any(wi>0 and inp[1] for wi,inp in zip(w,inputs))
        if any(result[:-1]) or not (result[-1]<0 or (result[-1]==0 and strict)):
            raise ValueError("noncontradiction")
        if result!=[F(v) for v in theory["result"]] or strict!=theory["strict"]:
            raise ValueError("corrupt conclusion")
    else:
        x=[F(v) for v in theory["model"]]
        if len(x)!=len(NAMES) or not all(satisfies(inp,x) for inp in inputs):
            raise ValueError("invalid real model")
def decide(out,name,inputs,seconds):
    # Native Boolean variables represent the individual original row assumptions;
    # every assumption is required; any learned conflict is supported by a proof.
    x,proof=fm(inputs)
    n=len(inputs);clauses=[[i+1] for i in range(n)]
    if proof is not None:
        a,strict,w=proof
        support=[i for i,v in enumerate(w) if v>0]
        if not support: raise ValueError("empty conflict")
        theory={"kind":"UNSAT","weights":[str(v) for v in w],"result":[str(v) for v in a],"strict":strict}
        separate_audit(inputs,theory)
        # Recheck the conflict subset itself before native clause generation.
        reduced={"kind":"UNSAT","weights":[str(w[i]) for i in support],
                 "result":theory["result"],"strict":strict}
        separate_audit([inputs[i] for i in support],reduced)
        clauses.append([-(i+1) for i in support])
    else:
        theory={"kind":"SAT","model":[str(v) for v in x]}
        separate_audit(inputs,theory)
    evidence=out/(name+".theory.json");src=out/(name+".cnf");cert=out/(name+".cert")
    dump(evidence,{"variables":NAMES,"rows":[{"coefficients":[str(v) for v in a],"strict":b} for a,b in inputs],"proof":theory})
    src.write_text("p cnf %d %d\n"%(n,len(clauses))+"".join(" ".join(map(str,c))+" 0\n" for c in clauses))
    try:
        p=subprocess.run([sys.executable,str(ROOT/"runtime/core/run.py"),str(src),str(cert),
          "--seconds",str(seconds),"--audit-seconds","15"],text=True,capture_output=True,timeout=seconds+25)
        raw=json.loads(p.stdout)
        if p.returncode or raw.get("status")!=theory["kind"] or not cert.is_file():
            return {"status":"UNKNOWN","reason":"native audit incomplete"}
        # Re-read serialized theory proof, rather than trusting in-memory data.
        archived=json.loads(evidence.read_text())
        reread=[(tuple(F(v) for v in r["coefficients"]),r["strict"]) for r in archived["rows"]]
        if reread!=inputs:raise ValueError("input drift")
        separate_audit(reread,archived["proof"])
        if theory["kind"]=="SAT":
            tokens=cert.read_text().split();assert tokens[0]=="v"
            assert all(i+1 in {int(v) for v in tokens[1:] if v!="v"} for i in range(n))
        return {"status":raw["status"],"cnf_sha256":digest(src),"certificate_sha256":digest(cert),
                "theory_sha256":digest(evidence)}
    except (subprocess.TimeoutExpired,ValueError,AssertionError,KeyError) as err:
        return {"status":"UNKNOWN","reason":type(err).__name__}
def gate(out,name,scope,conditions,claim,seconds):
    inputs=collect(scope,facts_for(scope))+conditions
    # Consistency is mandatory to prevent accepting everything from contradiction.
    b=decide(out,name+"_base",inputs,seconds)
    if b["status"]!="SAT":
        return {"query":name,"scope":scope,"base":b,"verdict":"BLOCKED_INCONSISTENT" if b["status"]=="UNSAT" else "UNKNOWN","export":False}
    yes=decide(out,name+"_claim",inputs+[claim],seconds)
    no=decide(out,name+"_negated",inputs+[negate(claim)],seconds)
    pair=(yes["status"],no["status"])
    verdict={("SAT","UNSAT"):"ENTAILED_SCOPED",("UNSAT","SAT"):"REFUTED_SCOPED",
             ("SAT","SAT"):"UNKNOWN_NOT_ENTAILED"}.get(pair,"UNKNOWN")
    # No automatic global proof-memory registration; only this scoped receipt.
    receipt={"query":name,"scope":scope,"sources":[f.source for f in facts_for(scope)],
             "conditions":[[list(map(str,r)),s] for r,s in conditions],
             "claim":[list(map(str,claim[0])),claim[1]],"base":b,"claim_test":yes,"negation_test":no,
             "verdict":verdict,"export":verdict=="ENTAILED_SCOPED"}
    return receipt
def queries():
    r=row
    return [
     ("positive_high_threshold",POS,[r(True,s=1,constant=F(-1,8))],r(True,h=1),"ENTAILED_SCOPED"),
     ("below_high_threshold",POS,[r(s=-1,constant=F(1,8))],r(h=-1),"ENTAILED_SCOPED"),
     ("positive_enstrophy_threshold",POS,[r(True,s=1,constant=F(-1025,2048))],r(True,z=1),"ENTAILED_SCOPED"),
     ("below_enstrophy_threshold",POS,[r(s=-1,constant=F(1025,2048))],r(z=-1),"ENTAILED_SCOPED"),
     ("enstrophy_growth_requires_high_growth",POS,[r(True,z=1)],r(True,h=1),"ENTAILED_SCOPED"),
     ("high_growth_implies_enstrophy_growth",POS,[r(True,h=1)],r(True,z=1),"UNKNOWN_NOT_ENTAILED"),
     ("negative_amplitude_high_growth",NEG,[],r(True,h=1),"REFUTED_SCOPED"),
     ("negative_amplitude_enstrophy_growth",NEG,[],r(True,z=1),"REFUTED_SCOPED"),
     ("zero_amplitude_energy_growth",ZERO_SCOPE,[],r(True,e=1),"REFUTED_SCOPED"),
     ("absolute_transfer_bound",INTERVAL,[],r(V=-1,constant=F(28845,4)),"ENTAILED_SCOPED"),
     ("positive_transfer_bound",INTERVAL,[],r(P=-1,constant=F(28845,4)),"ENTAILED_SCOPED"),
     ("negative_transfer_bound",INTERVAL,[],r(N=-1,constant=F(28845,4)),"ENTAILED_SCOPED"),
     ("signed_net_transfer_bound",INTERVAL,[],r(net=-1,constant=F(513,4)),"ENTAILED_SCOPED"),
     ("zero_net_forbids_reversible_exchange",INTERVAL,eq(net=1),r(P=-1),"UNKNOWN_NOT_ENTAILED"),
     ("inconsistent_premises_control",POS,[r(s=-1)],r(True,z=1),"BLOCKED_INCONSISTENT"),
    ]
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--seconds",type=float,default=10);a=p.parse_args()
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    results=[]
    for name,scope,cond,claim,expected in queries():
        receipt=gate(out,name,scope,cond,claim,a.seconds)
        dump(out/(name+".receipt.json"),receipt)
        print("NS_ORCH05_RELATION",json.dumps(receipt),flush=True)
        if receipt["verdict"]!=expected:raise RuntimeError((name,receipt,expected))
        results.append(receipt)
    rejected=0
    controls=[(R3,facts_for(INTERVAL)),(POS,[Fact(POS,"ORCH04_sampled",tuple([row(True,h=1)]),"NUMERICAL")]),
              (POS,[Fact(POS,"ORCH03_exact_rates",tuple([row(True,h=1)]))])]
    for scope,facts in controls:
        try:collect(scope,facts)
        except ValueError:rejected+=1
        else:raise RuntimeError("foreign input accepted")
    summary={"queries":len(results),"entailed":sum(r["verdict"]=="ENTAILED_SCOPED" for r in results),
         "refuted":sum(r["verdict"]=="REFUTED_SCOPED" for r in results),
         "unknown":sum(r["verdict"]=="UNKNOWN_NOT_ENTAILED" for r in results),
         "inconsistent_blocked":sum(r["verdict"]=="BLOCKED_INCONSISTENT" for r in results),
         "foreign_inputs_blocked":rejected,"universal_regularity":"UNKNOWN","registered_nhc_certificate":False,
         "scope":"analytic fixed-domain rows and independently audited native CNF only; not a general-purpose PDE proof compiler"}
    dump(out/"summary.json",summary)
    print("NS_ORCH05_SUMMARY",json.dumps(summary),flush=True)
if __name__=="__main__":main()
