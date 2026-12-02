#!/usr/bin/env python3
"""ORCH22: time-local heat references and certified, non-resetting handoffs."""
import argparse,itertools,json,sys
from fractions import Fraction as Q
from pathlib import Path
import ns_sat_adaptive_decomposition18 as old
import ns_sat_mixed_helicity21 as mixed
import ns_sat_unknown_frontier19 as frontier

g,lg,require=old.g,old.lg,old.require
ROOT=old.ROOT
SCOPE="R3_TIME_ADAPTIVE_REFERENCE_CONDITIONAL"
PARAMS=((Q(1,8),Q(7,8)),(Q(1,4),Q(3,4)),(Q(1,2),Q(2,3)),
        (Q(3,4),Q(1,2)),(Q(1),Q(1,4)),(Q(5,4),Q(1,4)),
        (Q(3,2),Q(1,8)),(Q(7,4),Q(1,16)))
ZERO_PARAMS=((Q(3,4),Q(0)),(Q(3,2),Q(0)),(Q(7,4),Q(0)),(Q(15,8),Q(0)))
K=Q(69,100)
R=g.row

def exp_decay(x):
    require(x>=0,"negative heat time")
    k=min(512,x.numerator//x.denominator)
    return min(Q(1,2**k),1/(1+x+x*x/2))

def exp_growth(x):
    require(x>=0,"negative growth")
    k=x//K;r=x-k*K
    if k>4096:return None
    return Q(2**k)/(1-r)

def stage(atoms,pairs,mask,start,end,eps,b,a):
    n=len(atoms);ids=[i for i in range(n) if mask&(1<<i)]
    require(0<=mask<2**n and eps>=0 and start>=0 and (end is None or end>start),
            "invalid stage")
    c=1-b/2-a
    require(b>0 and a>=0 and c>0 and (a>0 or not ids),"invalid dissipation")
    ledger=[];J=F=Q(0)
    for i in ids:
        for j in ids:
            row=pairs[i*n+j];rate=Q(row["rate"])
            f=exp_decay(rate*start)*(Q(1) if end is None else min(Q(1),rate*(end-start)))
            J+=f*Q(row["J"]);F+=f*Q(row["F"])
            ledger.append(dict(i=i,k=j,integral_factor=str(f)))
    V=sum((atoms[i]["m"]*exp_decay(atoms[i]["L"]**2*start)*
           (Q(1) if end is None else min(Q(1),atoms[i]["U"]**2*(end-start)))
           for i in ids),Q(0))
    H=J/(4*a) if ids else Q(0);B=exp_growth(H)
    X=None if B is None else B*(eps+F)
    valid=X is not None and X<b
    return dict(mask=mask,start=str(start),end=None if end is None else str(end),
        epsilon=str(eps),b=str(b),a=str(a),c=str(c),J=str(J),F=str(F),V=str(V),H=str(H),
        B=None if B is None else str(B),Xstar=None if X is None else str(X),
        Y=str(X/c) if valid else None,ledger=ledger,admitted=valid)

def audit_stage(atoms,pairs,r,mask,start,end,eps,b,a):
    n=len(atoms);ids={i for i in range(n) if (mask>>i)&1}
    require((r["mask"],Q(r["start"]),None if r["end"] is None else Q(r["end"]),
             Q(r["epsilon"]),Q(r["b"]),Q(r["a"]))==(mask,start,end,eps,b,a),"stage identity")
    c=(2-b-2*a)/2
    require(c>0 and Q(r["c"])==c and (a>0 or not ids),"dissipation drift")
    def heat(x):
        k=min(512,x//1)
        return min(Q(1,2**k),2/(2+2*x+x*x))
    expected=[p for p in pairs if p["i"] in ids and p["k"] in ids]
    require(len(expected)==len(r["ledger"])==len(ids)**2,"lost ordered pair")
    J=F=Q(0)
    for p,z in zip(expected,r["ledger"]):
        lam=atoms[p["i"]]["L"]**2+atoms[p["k"]]["L"]**2
        require(Q(p["rate"])==lam and (z["i"],z["k"])==(p["i"],p["k"]),"heat rate identity")
        w=heat(lam*start)
        if end is not None:w*=min(Q(1),lam*(end-start))
        require(Q(z["integral_factor"])==w,"time factor drift")
        J+=Q(p["J"])*w;F+=Q(p["F"])*w
    V=Q(0)
    for i in ids:
        x=atoms[i];w=heat(x["L"]**2*start)
        if end is not None:w*=min(Q(1),x["U"]**2*(end-start))
        V+=x["m"]*w
    H=J/(4*a) if ids else Q(0)
    require(tuple(Q(r[k]) for k in ("J","F","V","H"))==(J,F,V,H),"time budget drift")
    k=H//K
    if k>4096:
        require(r["B"] is None and r["Xstar"] is None and r["Y"] is None and not r["admitted"],
                "growth budget promoted");return False
    B=Q(100*2**k)/(100-100*H+69*k)
    X=B*(eps+F);valid=X<b
    require(Q(r["B"])==B and Q(r["Xstar"])==X and r["admitted"] is valid
            and r["Y"]==(str(X/c) if valid else None),"strict time bound drift")
    return valid

def initial_error(atoms,tau,mask):
    return tau+sum((x["m"] for i,x in enumerate(atoms) if not (mask>>i)&1),Q(0))

def dropped(atoms,mask,nextmask,T):
    require(nextmask&mask==nextmask,"unapproved reference addition")
    return sum((x["m"]*exp_decay(x["L"]**2*T) for i,x in enumerate(atoms)
                if (mask>>i)&1 and not (nextmask>>i)&1),Q(0))

def specs(atoms):
    n=len(atoms);full=(1<<n)-1
    for m in range(1<<n):
        for b,a in (PARAMS if m else ZERO_PARAMS):
            yield ("static",m,None,None,b,a,None,None)
    if not n:return
    top=max(x["L"] for x in atoms)
    fast=sum(1<<i for i,x in enumerate(atoms) if x["L"]==top)
    nextmasks=sorted({0,full^fast})
    for T,m2,(b,a) in itertools.product((Q(2)**p/top**2 for p in (-2,0,2,4,6)),
                                       nextmasks,PARAMS):
        # Use a small, explicit tail grid; no assertion of continuous optimum.
        tailparams=((Q(3,4),Q(1,2)),(Q(3,2),Q(1,8))) if m2 else ZERO_PARAMS[:2]
        for b2,a2 in tailparams:
            yield ("handoff",full,m2,T,b,a,b2,a2)

def candidate(atoms,tau,pairs,spec):
    mode,m,m2,T,b,a,b2,a2=spec
    eps=initial_error(atoms,tau,m)
    first=stage(atoms,pairs,m,Q(0),T,eps,b,a)
    second=None;delta=None;eps2=None
    valid=first["admitted"]
    if mode=="handoff":
        delta=dropped(atoms,m,m2,T)
        if valid:
            eps2=Q(first["Xstar"])+delta
            second=stage(atoms,pairs,m2,T,None,eps2,b2,a2)
            valid=second["admitted"]
    L=None
    if valid:
        L=Q(first["V"])+Q(first["Y"])
        if second:L+=Q(second["V"])+Q(second["Y"])
    return dict(scope=SCOPE,mode=mode,first=first,second=second,
        handoff_time=None if T is None else str(T),nextmask=m2,
        dropped_cap=None if delta is None else str(delta),
        carried_epsilon=None if eps2 is None else str(eps2),
        admitted=valid,clock=None if L is None else str(L),
        status="ADMITTED_CONDITIONAL" if valid else "UNKNOWN_CATALOG")

def audit(atoms,tau,pairs,spec,r):
    mode,m,m2,T,b,a,b2,a2=spec
    require((r["scope"],r["mode"],r["nextmask"],r["handoff_time"])==
        (SCOPE,mode,m2,None if T is None else str(T)),"foreign schedule")
    eps=tau+sum((x["m"] for i,x in enumerate(atoms) if i not in
                 [k for k in range(len(atoms)) if m&(1<<k)]),Q(0))
    first=r["first"];valid=audit_stage(atoms,pairs,first,m,Q(0),T,eps,b,a)
    clock=Q(first["Y"])+Q(first["V"]) if valid else Q(0)
    if mode=="handoff":
        require(m2&m==m2,"reference addition")
        delta=Q(0)
        for i,x in enumerate(atoms):
            if (m^m2)&(1<<i):
                z=x["L"]**2*T
                delta+=x["m"]*min(Q(1,2**min(512,z//1)),2/(2+2*z+z*z))
        require(Q(r["dropped_cap"])==delta,"lost dropped heat mass")
        if valid:
            eps2=Q(first["Xstar"])+delta
            require(Q(r["carried_epsilon"])==eps2 and r["second"] is not None,"reset error")
            valid=audit_stage(atoms,pairs,r["second"],m2,T,None,eps2,b2,a2)
            if valid:clock+=Q(r["second"]["Y"])+Q(r["second"]["V"])
        else:
            require(r["second"] is None and r["carried_epsilon"] is None,"failed stage advanced")
    else:
        require(r["second"] is None and r["dropped_cap"] is None and r["carried_epsilon"] is None,
                "unexpected handoff")
    require(r["admitted"] is valid and r["status"]==("ADMITTED_CONDITIONAL" if valid else "UNKNOWN_CATALOG")
        and r["clock"]==(str(clock) if valid else None),"final clock drift")
    return valid

def proof(out,t,row,source,seconds):
    out.mkdir();L=Q(row["clock"]);first=row["first"];second=row["second"]
    I=Q(first["Y"])+(Q(second["Y"]) if second else 0)
    V=Q(first["V"])+(Q(second["V"]) if second else 0)
    rows=[R(I=1),R(V=1),R(P=1),R(DH=1),R(I=-1,constant=I),R(V=-1,constant=V),
          R(I=1,V=1,P=-1),R(P=2,DH=-1)]
    nodes=[("gradient_clock",rows,R(P=-1,constant=L),"ENTAILED_SCOPED"),
           ("log_enstrophy_cap",rows,R(DH=-1,constant=2*L),"ENTAILED_SCOPED"),
           ("missing_error_clock",[x for i,x in enumerate(rows) if i!=4],
            R(P=-1,constant=L),"UNKNOWN_NOT_ENTAILED")]
    if second:
        x=Q(first["Xstar"]);d=Q(row["dropped_cap"]);e=Q(row["carried_epsilon"])
        base=[R(s=1),R(e=1),R(z=1),R(s=-1,constant=x),R(e=-1,constant=d)]
        bridge=R(s=1,e=1,z=-1)
        nodes.extend([("carried_handoff",base+[bridge],R(z=-1,constant=e),"ENTAILED_SCOPED"),
                      ("missing_handoff",base,R(z=-1,constant=e),"UNKNOWN_NOT_ENTAILED")])
    receipts=[];reject=0
    for name,premises,claim,want in nodes:
        msg=dict(schema="DRNAS_NS_TEMPORAL_REFERENCE22_PROOF",scope=SCOPE,
            descriptor_scope=t["scope"],case=t["case"],source=source,node=name,
            analytic_premises="symmetrized perturbation inequality, complete interval heat envelopes, no-reset handoff, standard continuation",
            rows=old.pc.canonical_rows(premises),claim=old.pc.canonical_rows([claim])[0])
        value=lg.emit(out,name,msg,premises,claim,want,seconds)
        require((value is not None)==(want=="ENTAILED_SCOPED"),"graph export")
        try:lg.replay(out,name,dict(msg,scope="T3"),premises,claim,want)
        except ValueError:reject+=1
        else:raise ValueError("foreign proof scope")
        receipts.append(dict(node=name,verdict=want))
    return dict(entailed=sum(r["verdict"]=="ENTAILED_SCOPED" for r in receipts),
        unknown=sum(r["verdict"]=="UNKNOWN_NOT_ENTAILED" for r in receipts),
        foreign_rejected=reject,relations=receipts)

def source_pairs(t):
    if t["scope"]==mixed.SCOPE:
        atoms,tau=mixed.parse(t);raw=mixed.matrix(atoms);mixed.audit_matrix(atoms,raw)
        return atoms,tau,raw,mixed.tables(raw)["signed_angular"]
    atoms,tau=old.parse(t);raw=old.matrix(atoms);old.audit_matrix(atoms,raw);n=len(atoms)
    for x in atoms:x["U"]=3*x["L"]
    pairs=[]
    for i,j in itertools.product(range(n),repeat=2):
        r=raw[i*n+j];q=raw[j*n+i]
        require(Q(r["J"])==Q(q["J"]),"asymmetric heat coefficient")
        f=min(Q(1,2),(Q(r["F"])+Q(q["F"]))/(2*Q(r["J"])))
        pairs.append(dict(r,factor=str(f),F=str(Q(r["J"])*f)))
    return atoms,tau,raw,pairs

def parent_baseline(out,t,atoms,tau,pairs):
    out.mkdir();scope,grid=old.SCOPE,old.GRID
    old.SCOPE,old.GRID=t["scope"],frontier.GRID
    try:
        indices=list(itertools.product(range(2**len(atoms)),range(len(old.GRID))))
        rows=[old.candidate(atoms,tau,pairs,m,p) for m,p in indices]
        g.dump(out/"candidates.json",rows);rows=lg.read(out/"candidates.json")
        valid={i for i,(r,(m,p)) in enumerate(zip(rows,indices),1)
            if old.audit_candidate(atoms,tau,pairs,r,m,p)}
        decisions=[];old.native(out,"parent_admission",rows,valid,decisions)
        g.dump(out/"decisions.json",decisions)
        return dict(candidates=len(rows),admitted=len(valid),status=decisions[0]["status"])
    finally:old.SCOPE,old.GRID=scope,grid

def run_case(out,t,seconds):
    out.mkdir();g.dump(out/"target.json",t);t=lg.read(out/"target.json")
    atoms,tau,raw,pairs=source_pairs(t)
    g.dump(out/"source_pairs.json",raw);g.dump(out/"sym_pairs.json",pairs)
    require(lg.read(out/"source_pairs.json")==raw and lg.read(out/"sym_pairs.json")==pairs,
            "source archive drift")
    pairs=lg.read(out/"sym_pairs.json")
    parent=parent_baseline(out/"baseline",t,atoms,tau,pairs)
    indices=list(specs(atoms));rows=[candidate(atoms,tau,pairs,s) for s in indices]
    g.dump(out/"candidates.json",rows);rows=lg.read(out/"candidates.json")
    require(len(rows)==len(indices),"lost schedule")
    valid={i for i,(r,s) in enumerate(zip(rows,indices),1) if audit(atoms,tau,pairs,s,r)}
    static={i for i in valid if rows[i-1]["mode"]=="static"}
    handoff=valid-static;decisions=[]
    old.native(out,"static",rows,static,decisions);old.native(out,"handoff",rows,handoff,decisions)
    chosen=None;graph=None;best_handoff=None;handoff_graph=None;tamper=0
    def score(i):return (-Q(rows[i-1]["clock"]),-i)
    if valid:
        best=max(valid,key=score)
        chosen=old.native(out,"best_schedule",rows,{best},decisions)
        require(chosen==best,"native selection mismatch")
        old.native(out,"strictly_better",rows,{i for i in valid if score(i)>score(best)},decisions)
    if handoff:
        best_handoff=max(handoff,key=score)
        require(old.native(out,"best_handoff",rows,{best_handoff},decisions)==best_handoff,
                "native handoff mismatch")
        row=rows[best_handoff-1];idx=indices[best_handoff-1]
        bads=(dict(row,carried_epsilon="0"),dict(row,dropped_cap=str(Q(row["dropped_cap"])+1)),
              dict(row,second=dict(row["second"],start="0")))
        for bad in bads:
            try:audit(atoms,tau,pairs,idx,bad)
            except ValueError:tamper+=1
            else:raise ValueError("tampered handoff accepted")
    g.dump(out/"decisions.json",decisions)
    source=dict(target_sha256=lg.sha(out/"target.json"),source_pairs_sha256=lg.sha(out/"source_pairs.json"),
        sym_pairs_sha256=lg.sha(out/"sym_pairs.json"),candidates_sha256=lg.sha(out/"candidates.json"),
        decisions_sha256=lg.sha(out/"decisions.json"),source_revision=lg.git_head(ROOT),
        consumer_sha256=lg.sha(Path(__file__)))
    if chosen:
        graph=proof(out/"graph",t,rows[chosen-1],dict(source,selected_index=chosen),seconds)
    if best_handoff and best_handoff!=chosen:
        handoff_graph=proof(out/"handoff_graph",t,rows[best_handoff-1],
                            dict(source,selected_index=best_handoff),seconds)
    direction=None
    if best_handoff:
        row=rows[best_handoff-1];T=Q(row["handoff_time"])
        # These are upper budgets, not observed rotations or exact shares.
        direction=[dict(atom=x["id"],axis=t["atoms"][i].get("axis",t["atoms"][i].get("frame")),
            helicity=t["atoms"][i].get("helicity"),initial_cap=str(x["m"]),
            handoff_cap=str(x["m"]*exp_decay(x["L"]**2*T)),
            retained_after=bool(row["nextmask"]&(1<<i))) for i,x in enumerate(atoms)]
    result=dict(case=t["case"],scope=t["scope"],baseline=parent,candidates=len(rows),
        static_admitted=len(static),handoff_admitted=len(handoff),admitted=len(valid),
        chosen_mode=None if chosen is None else rows[chosen-1]["mode"],
        best_clock=None if chosen is None else rows[chosen-1]["clock"],
        best_handoff_clock=None if best_handoff is None else rows[best_handoff-1]["clock"],
        handoff_time=None if best_handoff is None else rows[best_handoff-1]["handoff_time"],
        reference_direction_caps=direction,tamper_controls=tamper,
        native_sat=sum(d["status"]=="SAT" for d in decisions),
        native_unsat=sum(d["status"]=="UNSAT" for d in decisions),
        source=source,graph=graph,handoff_graph=handoff_graph,
        status="ADMITTED_CONDITIONAL" if valid else "UNKNOWN_CATALOG",
        registered_nhc_certificate=False,universal_regularity="UNKNOWN")
    g.dump(out/"summary.json",result);print("NS_ORCH22_CASE",json.dumps(result),flush=True)
    return result

def targets():
    tiny=lambda n:Q(1,2**n)
    base=mixed.tests()+[t for t in old.tests() if t["case"] in frontier.NAMES[:2]]
    return base+[
        mixed.target("sym_small_data_extended",[mixed.atom("a",Q(1,16),0,1,0,1,1)],Q(5,4)),
        mixed.target("moderate_mixed_cone",[mixed.atom("a",2,0,1,0,1,tiny(24)),
            mixed.atom("b",2,0,-1,0,1,tiny(24))],tiny(32)),
        mixed.target("scale_decay_handoff",[mixed.atom("slow",Q(1,2),0,1,0,1,tiny(48)),
            mixed.atom("fast",2,1,-1,8,1,tiny(48))],tiny(48))]

def main():
    if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(100000)
    require(2*(Q(1,3)+Q(1,81)+Q(1,1215))>K,"ln2 lower bound")
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--seconds",type=float,default=10);a=p.parse_args()
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    ts=targets();results=[];failures=[]
    for i,t in enumerate(ts):
        try:results.append(run_case(out/("case_%02d"%i),t,a.seconds))
        except (ValueError,RuntimeError,AssertionError,KeyError,ArithmeticError,OSError) as exc:
            failures.append(dict(case=t["case"],reason=type(exc).__name__+": "+str(exc)))
    by={r["case"]:r for r in results}
    for name in ("sym_small_data_extended","scale_decay_handoff"):
        r=by.get(name,{})
        if not (r.get("static_admitted",0)>0 if name=="sym_small_data_extended" else r.get("handoff_admitted",0)>0):
            failures.append(dict(case=name,reason="positive control failed"))
    for name in ("strong_broad_overlap","unresolved_remainder"):
        if name not in by or by[name]["baseline"]["status"]!="UNSAT":
            failures.append(dict(case=name,reason="original baseline regression"))
    graphs=[z for r in results for z in (r["graph"],r["handoff_graph"]) if z]
    summary=dict(scope=SCOPE,cases=len(ts),completed=len(results),
        candidates=sum(r["candidates"] for r in results),baseline_candidates=sum(r["baseline"]["candidates"] for r in results),
        baseline_admitted_cases=sum(bool(r["baseline"]["admitted"]) for r in results),
        static_admitted_cases=sum(bool(r["static_admitted"]) for r in results),
        handoff_admitted_cases=sum(bool(r["handoff_admitted"]) for r in results),
        combined_admitted_cases=sum(bool(r["admitted"]) for r in results),
        new_vs_baseline=sum(not r["baseline"]["admitted"] and bool(r["admitted"]) for r in results),
        handoff_only_cases=sum(not r["static_admitted"] and bool(r["handoff_admitted"]) for r in results),
        original_unknown_status={name:by.get(name,{}).get("status","UNTESTED") for name in frontier.NAMES[:2]},
        native_sat=sum(r["native_sat"] for r in results),native_unsat=sum(r["native_unsat"] for r in results),
        graph_entailments=sum(z["entailed"] for z in graphs),graph_unknown=sum(z["unknown"] for z in graphs),
        failures=failures,registered_nhc_certificate=False,universal_regularity="UNKNOWN",
        open_obligation="Certify actual nonlinear orientation evolution or a controlling reference for arbitrary data; no heat-reference inference about actual rotation")
    g.dump(out/"summary.json",dict(summary,results=results));print("NS_ORCH22_SUMMARY",json.dumps(summary),flush=True)
    if failures:raise RuntimeError("ORCH22 temporal reference regression failed")

if __name__=="__main__":main()
