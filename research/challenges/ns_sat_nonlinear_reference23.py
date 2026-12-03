#!/usr/bin/env python3
"""ORCH23: finite nonlinear Picard/Duhamel reference, full residual and handoff."""
import argparse,json,sys
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import ns_sat_time_adaptive22 as prev
import ns_sat_adaptive_decomposition18 as old
g,lg,require=prev.g,prev.lg,prev.require

def R(strict=False,**kw):
    # The legacy affine builder silently drops unknown keyword names.
    # Fail closed locally, without changing old certificates or the global IR.
    unknown=set(kw)-set(g.NAMES)-{'constant'}
    if unknown:raise ValueError('unknown affine symbols: '+','.join(sorted(unknown)))
    return g.row(strict,**kw)

def check_symbols():
    require({'I','V','P','N','DH','s','e','h','z'}<=set(g.NAMES),'missing affine variables')
    for key in ('C','d','unregistered_symbol'):
        try:R(**{key:1})
        except ValueError:pass
        else:raise ValueError('unknown symbol accepted')
    require(R(N=1)[0][g.NAMES.index('N')]==1 and R(e=1)[0][g.NAMES.index('e')]==1,'symbol mapping drift')
SCOPE="R3_NONLINEAR_PICARD_REFERENCE_CONDITIONAL"
SOURCE="7966ca8099be6c068ef66baefcf5799291519a98"
PREC=24

def root_cap(x):
    require(x>=0,"negative radical")
    if not x:return Q(0),0
    e=(x.numerator.bit_length()-x.denominator.bit_length())//2
    while x<Q(2)**(2*e):e-=1
    while x>=Q(2)**(2*(e+1)):e+=1
    step=Q(2)**(e-PREC);z=x/step**2
    k=isqrt(z.numerator//z.denominator)
    if k*k*z.denominator<z.numerator:k+=1
    return k*step,e

def check_root(x,y,e):
    require(type(e) is int and y>=0,"invalid root")
    if not x:
        require(y==0 and e==0,"zero root");return
    step=Q(2)**(e-PREC)
    require(Q(2)**(2*e)<=x<Q(2)**(2*e+2) and (y/step).denominator==1
            and y>0 and (y-step)**2<x<=y*y,"root rounding drift")

def stage(atoms,pairs,mask,start,end,eps,b,a,level):
    heat=prev.stage(atoms,pairs,mask,start,end,eps,b,a)
    J,F,V=map(Q,(heat["J"],heat["F"],heat["V"]));correction=Q(0);ledger=[]
    for n in range(level):
        # Difference solves the heat equation forced by the FULL preceding
        # residual. The L2_t X0 difference cap follows from X'+Y<=r.
        U=F*F/2;root,e=root_cap(J/2);cross=F*root
        Jnew=J+2*cross+U;Fnew=cross+U/2;Vnew=V+F
        ledger.append(dict(order=n+1,J_in=str(J),F_in=str(F),V_in=str(V),
            difference_Xminus1_and_X1_cap=str(F),difference_L2X0_squared=str(U),
            sqrt_J_over_2_upper=str(root),root_exponent=e,cross=str(cross),
            J_out=str(Jnew),F_out=str(Fnew),V_out=str(Vnew)))
        correction+=F;J,F,V=Jnew,Fnew,Vnew
    c=Q(heat["c"]);H=J/(4*a) if mask else Q(0)
    B=prev.exp_growth(H);X=None if B is None else B*(eps+F)
    valid=X is not None and X<b
    return dict(heat=heat,level=level,ledger=ledger,J=str(J),F=str(F),V=str(V),
        correction=str(correction),c=str(c),H=str(H),B=None if B is None else str(B),
        Xstar=None if X is None else str(X),Y=str(X/c) if valid else None,admitted=valid)

def audit_stage(atoms,pairs,r,mask,start,end,eps,b,a,level):
    heat=r["heat"];prev.audit_stage(atoms,pairs,heat,mask,start,end,eps,b,a)
    j,f,v=map(Q,(heat["J"],heat["F"],heat["V"]))
    require(r["level"]==level and len(r["ledger"])==level,"lost correction")
    carry=Q(0)
    for k,z in enumerate(r["ledger"],1):
        require(z["order"]==k and tuple(Q(z[s]) for s in ("J_in","F_in","V_in",
                "difference_Xminus1_and_X1_cap"))==(j,f,v,f),"nonlinear source drift")
        y=Q(z["sqrt_J_over_2_upper"]);check_root(j/2,y,z["root_exponent"])
        h=f**2/2;cross=f*y
        require(Q(z["difference_L2X0_squared"])==h and Q(z["cross"])==cross,"difference budget")
        carry+=f
        # Expand independently, keeping cross and self terms.
        j2=j+f*(2*y+f/2);f2=f*(y+f/4);v2=v+f
        require(tuple(Q(z[s]) for s in ("J_out","F_out","V_out"))==(j2,f2,v2),"full nonlinear residual")
        j,f,v=j2,f2,v2
    c=(2-b-2*a)/2;H=j/(4*a) if mask else Q(0)
    require(tuple(Q(r[s]) for s in ("J","F","V","correction","c","H"))==(j,f,v,carry,c,H),"final ledger")
    k=H//prev.K;B=None if k>4096 else Q(100*2**k)/(100-100*H+69*k)
    X=None if B is None else B*(eps+f);valid=X is not None and X<b
    require(r["B"]==(None if B is None else str(B)) and r["Xstar"]==(None if X is None else str(X))
            and r["admitted"] is valid and r["Y"]==(str(X/c) if valid else None),"bootstrap drift")
    return valid

def specs(atoms):
    # Same parent schedule grid for paired static/temporal baseline;
    # every nonempty reference also tested at Picard orders 1 and 2.
    for spec in prev.specs(atoms):
        yield spec,0
        if spec[1]:
            yield spec,1
            yield spec,2

def candidate(atoms,tau,pairs,spec,level):
    mode,m,m2,T,b,a,b2,a2=spec
    eps=prev.initial_error(atoms,tau,m)
    first=stage(atoms,pairs,m,Q(0),T,eps,b,a,level)
    valid=first["admitted"];second=delta=correction=eps2=None
    if mode=="handoff":
        delta=prev.dropped(atoms,m,m2,T);correction=Q(first["correction"])
        if valid:
            eps2=Q(first["Xstar"])+delta+correction
            # Return to the ORIGINAL-time heat reference, not a reset solution.
            second=prev.stage(atoms,pairs,m2,T,None,eps2,b2,a2)
            valid=second["admitted"]
    L=None;orientation=None
    if valid:
        L=Q(first["V"])+Q(first["Y"])
        orientation=Q(first["Y"])
        if second:L+=Q(second["V"])+Q(second["Y"]);orientation+=Q(second["Y"])
    return dict(scope=SCOPE,mode=mode,level=level,first=first,second=second,
        handoff_time=None if T is None else str(T),nextmask=m2,
        dropped_cap=None if delta is None else str(delta),
        removed_correction_cap=None if correction is None else str(correction),
        carried_epsilon=None if eps2 is None else str(eps2),
        admitted=valid,clock=None if L is None else str(L),
        curl_error_clock=None if orientation is None else str(orientation),
        status="ADMITTED_CONDITIONAL" if valid else "UNKNOWN_CATALOG")

def audit(atoms,tau,pairs,spec,level,r):
    mode,m,m2,T,b,a,b2,a2=spec
    require((r["scope"],r["mode"],r["level"],r["nextmask"],r["handoff_time"])==
        (SCOPE,mode,level,m2,None if T is None else str(T)),"foreign schedule")
    eps=tau+sum((x["m"] for i,x in enumerate(atoms) if not (m>>i)&1),Q(0))
    first=r["first"];valid=audit_stage(atoms,pairs,first,m,Q(0),T,eps,b,a,level)
    L=Q(first["V"])+Q(first["Y"]) if valid else Q(0);I=Q(first["Y"]) if valid else Q(0)
    if mode=="handoff":
        require(m2&m==m2,"reference addition")
        delta=Q(0)
        for i,x in enumerate(atoms):
            if (m^m2)&(1<<i):
                z=x["L"]**2*T
                delta+=x["m"]*min(Q(1,2**min(512,z//1)),2/(2+2*z+z*z))
        correction=sum((Q(z["F_in"]) for z in first["ledger"]),Q(0))
        require(Q(r["dropped_cap"])==delta and Q(r["removed_correction_cap"])==correction,"lost reference mass")
        if valid:
            eps2=Q(first["Xstar"])+delta+correction
            require(Q(r["carried_epsilon"])==eps2 and r["second"] is not None,"reset error")
            valid=prev.audit_stage(atoms,pairs,r["second"],m2,T,None,eps2,b2,a2)
            if valid:
                I+=Q(r["second"]["Y"]);L+=Q(r["second"]["V"])+Q(r["second"]["Y"])
        else:
            require(r["second"] is None and r["carried_epsilon"] is None,"failed stage advanced")
    else:
        require(all(r[k] is None for k in ("second","carried_epsilon","dropped_cap","removed_correction_cap")),"unexpected handoff")
    require(r["admitted"] is valid and r["status"]==("ADMITTED_CONDITIONAL" if valid else "UNKNOWN_CATALOG")
        and r["clock"]==(str(L) if valid else None) and r["curl_error_clock"]==(str(I) if valid else None),"clock drift")
    return valid

def graph(out,t,r,source,seconds):
    out.mkdir();I=Q(r["curl_error_clock"]);L=Q(r["clock"]);V=L-I
    base=[R(I=1),R(V=1),R(P=1),R(N=1),R(DH=1),R(I=-1,constant=I),R(V=-1,constant=V),
          R(I=1,V=1,P=-1),R(I=1,N=-1),R(P=2,DH=-1)]
    nodes=[("gradient_clock",base,R(P=-1,constant=L),"ENTAILED_SCOPED"),
           ("curl_error_clock",base,R(N=-1,constant=I),"ENTAILED_SCOPED"),
           ("log_enstrophy_cap",base,R(DH=-1,constant=2*L),"ENTAILED_SCOPED"),
           ("missing_error_clock",[x for i,x in enumerate(base) if i!=5],R(N=-1,constant=I),"UNKNOWN_NOT_ENTAILED")]
    if r["second"]:
        x=Q(r["first"]["Xstar"]);d=Q(r["dropped_cap"]);h=Q(r["removed_correction_cap"]);e=Q(r["carried_epsilon"])
        b=[R(s=1),R(e=1),R(h=1),R(z=1),R(s=-1,constant=x),R(e=-1,constant=d),
           R(h=-1,constant=h),R(s=1,e=1,h=1,z=-1)]
        nodes.extend([("full_handoff",b,R(z=-1,constant=e),"ENTAILED_SCOPED"),
                      ("missing_correction_cap",[v for i,v in enumerate(b) if i!=6],
                       R(z=-1,constant=e),"UNKNOWN_NOT_ENTAILED")])
    receipts=[]
    for name,premises,claim,want in nodes:
        msg=dict(schema="DRNAS_NS_NONLINEAR_REFERENCE23_PROOF",scope=SCOPE,
            descriptor_scope=t["scope"],case=t["case"],source=source,node=name,
            analytic_premises="finite full-space Picard residual; heat comparison; all correction/error carried; continuation",
            symbols={"I":"error X1 integral","V":"reference X1 integral","P":"full X1 integral","N":"curl error integral","DH":"log enstrophy growth","s":"outgoing error","e":"dropped heat","h":"removed correction","z":"incoming error"},
            rows=old.pc.canonical_rows(premises),claim=old.pc.canonical_rows([claim])[0])
        value=lg.emit(out,name,msg,premises,claim,want,seconds)
        require((value is not None)==(want=="ENTAILED_SCOPED"),"graph export")
        try:lg.replay(out,name,dict(msg,scope="T3"),premises,claim,want)
        except ValueError:pass
        else:raise ValueError("foreign proof scope")
        receipts.append(dict(node=name,verdict=want))
    return dict(entailed=sum(v["verdict"]=="ENTAILED_SCOPED" for v in receipts),
        unknown=sum(v["verdict"]=="UNKNOWN_NOT_ENTAILED" for v in receipts),relations=receipts)

def run_case(out,t,seconds):
    out.mkdir();g.dump(out/"target.json",t);t=lg.read(out/"target.json")
    atoms,tau,raw,pairs=prev.source_pairs(t)
    g.dump(out/"source_pairs.json",raw);g.dump(out/"sym_pairs.json",pairs)
    require(lg.read(out/"source_pairs.json")==raw and lg.read(out/"sym_pairs.json")==pairs,"source drift")
    pairs=lg.read(out/"sym_pairs.json")
    indices=list(specs(atoms));rows=[candidate(atoms,tau,pairs,s,l) for s,l in indices]
    g.dump(out/"candidates.json",rows);rows=lg.read(out/"candidates.json")
    require(len(rows)==len(indices),"lost schedule")
    valid={i for i,(r,(s,l)) in enumerate(zip(rows,indices),1) if audit(atoms,tau,pairs,s,l,r)}
    base={i for i in valid if rows[i-1]["level"]==0};corrected=valid-base
    # Compare every level-zero row to the exact parent arithmetic and clock.
    for i,(s,l) in enumerate(indices,1):
        if l==0:
            p=prev.candidate(atoms,tau,pairs,s)
            require(p["admitted"]==rows[i-1]["admitted"] and p["clock"]==rows[i-1]["clock"],"parent regression")
    decisions=[]
    old.native(out,"parent_admission",rows,base,decisions)
    old.native(out,"corrected_admission",rows,corrected,decisions)
    score=lambda i:(-Q(rows[i-1]["clock"]),-i)
    chosen=None;best_corrected=None
    for label,pool in (("combined",valid),("corrected",corrected)):
        if pool:
            best=max(pool,key=score);i=old.native(out,label+"_best",rows,{best},decisions)
            require(i==best,"native choice drift")
            old.native(out,label+"_better",rows,{k for k in pool if score(k)>score(best)},decisions)
            if label=="combined":chosen=i
            else:best_corrected=i
    tamper=0
    # Even rejected nonlinear candidates must have complete budgets.
    i=best_corrected or next((i for i,r in enumerate(rows,1) if r["level"]>0),None)
    if i:
        r=rows[i-1];s,l=indices[i-1];f=r["first"];z=f["ledger"][0]
        bads=[dict(r,scope="T3"),dict(r,first=dict(f,ledger=f["ledger"][:-1])),
            dict(r,first=dict(f,ledger=[dict(z,F_out=str(Q(z["F_out"])+1))]+f["ledger"][1:])),
            dict(r,first=dict(f,ledger=[dict(z,difference_L2X0_squared=str(Q(z["difference_L2X0_squared"])+1))]+f["ledger"][1:]))]
        for bad in bads:
            try:audit(atoms,tau,pairs,s,l,bad)
            except ValueError:tamper+=1
            else:raise ValueError("tamper accepted")
    handoff=next((k for k in sorted(corrected) if rows[k-1]["second"]),None)
    if handoff:
        r=rows[handoff-1];s,l=indices[handoff-1]
        for bad in (dict(r,carried_epsilon=str(Q(r["carried_epsilon"])+1)),
                    dict(r,removed_correction_cap=str(Q(r["removed_correction_cap"])+1)),
                    dict(r,second=dict(r["second"],start="0"))):
            try:audit(atoms,tau,pairs,s,l,bad)
            except ValueError:tamper+=1
            else:raise ValueError("handoff tamper accepted")
    g.dump(out/"decisions.json",decisions)
    source=dict(target_sha256=lg.sha(out/"target.json"),source_pairs_sha256=lg.sha(out/"source_pairs.json"),
        sym_pairs_sha256=lg.sha(out/"sym_pairs.json"),candidates_sha256=lg.sha(out/"candidates.json"),
        decisions_sha256=lg.sha(out/"decisions.json"),source_revision=lg.git_head(old.ROOT),consumer_sha256=lg.sha(Path(__file__)))
    graphs=[]
    for tag,i in (("best_graph",chosen),("nonlinear_graph",best_corrected)):
        if i and (tag=="best_graph" or i!=chosen):
            graphs.append(graph(out/tag,t,rows[i-1],dict(source,selected_index=i),seconds))
    result=dict(case=t["case"],scope=t["scope"],candidates=len(rows),baseline_admitted=len(base),
        corrected_admitted=len(corrected),admitted=len(valid),best_level=None if not chosen else rows[chosen-1]["level"],
        baseline_clock=None if not base else rows[max(base,key=score)-1]["clock"],
        best_clock=None if not chosen else rows[chosen-1]["clock"],
        best_corrected_clock=None if not best_corrected else rows[best_corrected-1]["clock"],
        corrected_handoffs=sum(bool(rows[k-1]["second"]) for k in corrected),
        tamper_controls=tamper,native_sat=sum(d["status"]=="SAT" for d in decisions),
        native_unsat=sum(d["status"]=="UNSAT" for d in decisions),source=source,graphs=graphs,
        status="ADMITTED_CONDITIONAL" if valid else "UNKNOWN_CATALOG",registered_nhc_certificate=False,universal_regularity="UNKNOWN")
    g.dump(out/"summary.json",result);print("NS_ORCH23_R3",json.dumps(dict(result,source=None,graphs=None)),flush=True);return result

def main():
    if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(100000)
    check_symbols()
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--seconds",type=float,default=10);a=p.parse_args()
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    ts=prev.targets();results=[run_case(out/("case_%02d"%i),t,a.seconds) for i,t in enumerate(ts)]
    require(sum(bool(r["baseline_admitted"]) for r in results)==8,"ORCH22 same-data admission regression")
    require(any(r["corrected_admitted"] for r in results),"no positive nonlinear control")
    summary=dict(scope=SCOPE,cases=len(ts),completed=len(results),candidates=sum(r["candidates"] for r in results),
        baseline_admitted_cases=sum(bool(r["baseline_admitted"]) for r in results),
        corrected_admitted_cases=sum(bool(r["corrected_admitted"]) for r in results),
        combined_admitted_cases=sum(bool(r["admitted"]) for r in results),
        corrected_only_cases=sum(not r["baseline_admitted"] and bool(r["corrected_admitted"]) for r in results),
        improved_clock_cases=sum(r["baseline_clock"] is not None and Q(r["best_clock"])<Q(r["baseline_clock"]) for r in results),
        original_unknown_status={r["case"]:r["status"] for r in results if r["case"] in ("strong_broad_overlap","unresolved_remainder")},
        native_sat=sum(r["native_sat"] for r in results),native_unsat=sum(r["native_unsat"] for r in results),
        graph_entailments=sum(z["entailed"] for r in results for z in r["graphs"]),
        graph_unknown=sum(z["unknown"] for r in results for z in r["graphs"]),tamper_controls=sum(r["tamper_controls"] for r in results),
        registered_nhc_certificate=False,universal_regularity="UNKNOWN",
        open_obligation="Uniform nonlinear orientation/continuation for arbitrary R3 data; no pointwise direction guarantee from curl error clock")
    g.dump(out/"summary.json",dict(summary,results=results));print("NS_ORCH23_SUMMARY",json.dumps(summary),flush=True)

if __name__=="__main__":main()
