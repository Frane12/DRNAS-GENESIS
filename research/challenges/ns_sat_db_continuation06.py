#!/usr/bin/env python3
"""Source-bound DB11 Taylor/shell worker with mandatory native SAT entailment.
Research-only; existing DB11 comparison lemma is assumed and must be reviewed.
No finite candidate failure is interpreted as PDE blow-up.
"""
import argparse,json,subprocess,sys
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from ns_db10_taylor_shells import ShellTaylor,Shells,controls,enclosure,shell_step,D
import ns_sat_relation_gate05 as g
ROOT=Path(__file__).resolve().parents[2]

def guarded_claim(out,name,margin,seconds):
    # Local typed variable s is an exact rational margin. Not the amplitude
    # scope of ORCH05: these rows are constructed only by this verifier.
    b=g.eq(s=1,constant=-margin)
    c=g.row(True,s=1)
    base=g.decide(out,name+"_base",b,seconds)
    if base["status"]!="SAT":return dict(verdict="UNKNOWN",base=base)
    yes=g.decide(out,name+"_claim",b+[c],seconds)
    no=g.decide(out,name+"_neg",b+[g.negate(c)],seconds)
    label={("SAT","UNSAT"):"ENTAILED_SCOPED",("UNSAT","SAT"):"REFUTED_SCOPED"}.get((yes["status"],no["status"]),"UNKNOWN")
    return dict(verdict=label,margin=str(margin),base=base,claim=yes,negation=no)

def select(out,name,options,seconds):
    # Each candidate variable means permission to use one exact replayed
    # comparison witness. Failed/unknown candidates cannot be chosen.
    n=len(options);assert n
    valid=[i for i,o in enumerate(options,1) if o.get("gate",{}).get("verdict")=="ENTAILED_SCOPED"]
    if valid:
        floor=min(F(options[i-1]["total_error"]) for i in valid)
        valid=[i for i in valid if F(options[i-1]["total_error"])==floor]
    clauses=[list(range(1,n+1))]+[[-i,-j] for i in range(1,n+1) for j in range(i+1,n+1)]
    clauses.extend([-i] for i in range(1,n+1) if i not in valid)
    src=out/(name+".cnf");cert=out/(name+".cert")
    src.write_text("p cnf %d %d\n"%(n,len(clauses))+"".join(" ".join(map(str,c))+" 0\n" for c in clauses))
    p=subprocess.run([sys.executable,str(ROOT/"runtime/core/run.py"),str(src),str(cert),
         "--seconds",str(seconds),"--audit-seconds","15"],text=True,capture_output=True,timeout=seconds+25)
    ans=json.loads(p.stdout)
    if p.returncode or ans.get("status") not in ("SAT","UNSAT") or not cert.is_file():
        return None,dict(verdict="UNKNOWN")
    evidence=dict(native=ans["status"],cnf_sha256=g.digest(src),certificate_sha256=g.digest(cert),
                  eligible=valid,scope="finite candidate authorization only")
    if ans["status"]=="UNSAT":
        assert not valid
        return None,dict(evidence,verdict="NO_AUTHORIZED_CANDIDATE")
    chosen=[int(x) for x in cert.read_text().split()[1:] if x!="v" and 0<int(x)<=n]
    assert len(chosen)==1 and chosen[0] in valid
    return chosen[0]-1,dict(evidence,verdict="AUTHORIZED",chosen=chosen[0]-1)

def verify_polynomial(sh,m,cs,end,b,Y,U,H):
    # Recompute the exact full residual including all product modes.
    if not np.array_equal(cs[0],b):raise ValueError("incoming reference mismatch")
    if not np.array_equal(np.sum(np.stack(cs),axis=0,dtype=np.int64),end):raise ValueError("endpoint mismatch")
    m.s.check(end)
    _,R,RR=m.shell_residual(cs,H,sh.L)
    C,tail,V,W=sh.coeff(m.weights(cs))
    assert len(Y)==len(U)==sh.L+1 and all(y>=0 for y in Y)
    q,f=sh.comparison(U,C,tail,V,W,[F(0)]*len(Y))
    h=F(1,H)
    enc=[enclosure(y,a,b,[r[i] for r in RR],h) for i,(y,a,b) in enumerate(zip(Y,q,f))]
    if any(v is None for v in enc):return None
    E=[v[0] for v in enc];peak=[v[1] for v in enc]
    # Last component is the complete infinite tail of the true error.
    # No reset, no removal of a band. The strict comparison barrier
    # is the minimum over ALL components and the incoming bounds.
    margin=min(min(c-p,c-y) for c,p,y in zip(U,peak,Y))
    err=sh.error_xminus(E);ref=m.s.norms(end,D,True)
    return dict(E=E,peak=peak,margin=margin,err=err,ref=ref,q=q,f=f,RR=RR,
      residual_integral=h*sum(v/(j+1) for j,(v,_) in enumerate(R)),tail_cap=U[-1])

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--case",choices=("shear","cyclic"),required=True);p.add_argument("--ratio",required=True)
    p.add_argument("--K",type=int,default=3);p.add_argument("--L",type=int,default=4)
    p.add_argument("--H",type=int,default=128);p.add_argument("--orders",default="3,4")
    p.add_argument("--maxsteps",type=int,default=8);p.add_argument("--seconds",type=float,default=10)
    a=p.parse_args();out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    orders=sorted(set(map(int,a.orders.split(","))))
    assert 2<=a.K<=6 and 2<=a.L<=8 and all(2<=j<=6 for j in orders) and a.H>=32 and a.H&(a.H-1)==0
    methods={j:ShellTaylor(a.K,j) for j in orders};sh=Shells(a.K,a.L)
    controls(methods[orders[0]],sh)
    b=methods[orders[0]].s.initial(F(a.ratio),a.case);Y=[F(0)]*(a.L+1);t=F(0);H=a.H
    # The strict comparison gate must refuse equality and negative margin.
    for name,value,expected in (("positive",F(1,1000),"ENTAILED_SCOPED"),("zero",F(0),"REFUTED_SCOPED"),("negative",F(-1,1000),"REFUTED_SCOPED")):
        rr=guarded_claim(out,"control_"+name,value,a.seconds)
        assert rr["verdict"]==expected
    chain=[];attempts=0;reason="STEP_BUDGET"
    initial_gate=guarded_claim(out,"initial_strict_entry",2-methods[orders[0]].s.norms(b,D,True),a.seconds)
    if initial_gate["verdict"]=="UNKNOWN":raise RuntimeError("initial native tail gate incomplete")
    g.dump(out/"initial_gate.json",initial_gate)
    entry=initial_gate["verdict"]=="ENTAILED_SCOPED"
    for step in range(a.maxsteps):
        if entry:reason="STRICT_ENTRY_RESEARCH";break
        accepted=False
        for retry in range(4):
            attempts+=1;prefix=f"step_{step:03d}_try_{retry}"
            options=[];objects=[]
            for j,m in methods.items():
                stem=prefix+f"_p{j}"
                try:
                    cs,end=m.candidate(b,H)
                    _,_,RR=m.shell_residual(cs,H,sh.L)
                    C,tail,V,W=sh.coeff(m.weights(cs))
                    result=shell_step(sh,Y,C,tail,V,W,RR,F(1,H))
                    if result is None:
                        options.append(dict(order=j,verdict="UNKNOWN_COMPARISON"));objects.append(None);continue
                    E,U,q,f,it=result
                    # Archive exact coefficients (not floating numerical proposals);
                    # replay the whole residual and comparison from those bytes.
                    path=out/(stem+".npz");np.savez_compressed(path,cs=np.stack(cs),end=end)
                    with np.load(path,allow_pickle=False) as z:
                        archived=list(z["cs"]);end2=z["end"]
                    audit=verify_polynomial(sh,m,archived,end2,b,Y,U,H)
                    if audit is None:
                        options.append(dict(order=j,verdict="UNKNOWN_REPLAY"));objects.append(None);continue
                    assert audit["E"]==E and audit["q"]==q and audit["f"]==f
                    gate=guarded_claim(out,stem,audit["margin"],a.seconds)
                    record=dict(order=j,gate=gate,total_error=str(audit["err"]),ref=str(audit["ref"]),
                        endpoint=[str(x) for x in E],caps=[str(x) for x in U],
                        peaks=[str(x) for x in audit["peak"]],rates=[str(x) for x in q],
                        forcing=[str(x) for x in f],tail_cap=str(U[-1]),
                        residual_shell_coeff=[[str(v) for v in r] for r in audit["RR"]],
                        polynomial_sha256=g.digest(path),polynomial=path.name,
                        residual_integral=str(audit["residual_integral"]))
                    options.append(record);objects.append((end2,E,audit))
                except ArithmeticError as err:
                    options.append(dict(order=j,verdict="UNKNOWN_ARITHMETIC",reason=str(err)));objects.append(None)
            selected,decision=select(out,prefix+"_selection",options,a.seconds)
            g.dump(out/(prefix+".json"),dict(t=str(t),h=str(F(1,H)),incoming=[str(x) for x in Y],
                options=options,decision=decision))
            if selected is None:H*=2;continue
            end,E,audit=objects[selected]
            total=audit["ref"]+audit["err"]
            # Separate strict-entry test: failure is not failure of this slab.
            tail_gate=guarded_claim(out,prefix+"_strict_entry",2-total,a.seconds)
            if tail_gate["verdict"]=="UNKNOWN":reason="UNKNOWN_TAIL_GATE";break
            row=dict(start=str(t),end=str(t+F(1,H)),order=options[selected]["order"],
                incoming=[str(x) for x in Y],outgoing=[str(x) for x in E],error_Xminus=str(audit["err"]),
                reference_Xminus=str(audit["ref"]),total_Xminus=str(total),infinite_tail_cap=str(audit["tail_cap"]),
                selected=selected,decision=decision,tail_gate=tail_gate["verdict"],archive=prefix+".json")
            t+=F(1,H);b=end;Y=E;chain.append(row);accepted=True
            print("NS_ORCH06_DB_STEP",json.dumps(row),flush=True)
            entry=tail_gate["verdict"]=="ENTAILED_SCOPED"
            if entry:reason="STRICT_ENTRY_RESEARCH"
            break
        if not accepted:
            if reason!="UNKNOWN_TAIL_GATE":reason="NO_AUTHORIZED_CANDIDATE"
            break
    # Check exact continuity of all archived carried bounds and times.
    for left,right in zip(chain,chain[1:]):
        assert left["end"]==right["start"] and left["outgoing"]==right["incoming"]
    summary=dict(case=a.case,ratio=a.ratio,K=a.K,L=a.L,orders=orders,accepted=len(chain),attempts=attempts,
        time=str(t),reason=reason,strict_entry=entry,carried_error=[str(x) for x in Y],
        scope="DB11 rational shell comparison on specified T3 datum; research-only",universal_regularity="UNKNOWN",
        registered_nhc_certificate=False,chain=chain)
    g.dump(out/"summary.json",summary)
    print("NS_ORCH06_DB_SUMMARY",json.dumps({k:v for k,v in summary.items() if k!="chain"}),flush=True)
if __name__=="__main__":main()
