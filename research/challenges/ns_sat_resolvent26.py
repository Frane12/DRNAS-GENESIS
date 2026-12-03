#!/usr/bin/env python3
"""R3 finite Picard bounds with frequency-resolved Duhamel resolvents."""
import argparse,json,sys
from fractions import Fraction as Q
from pathlib import Path
import ns_sat_nonlinear_reference23 as nl
import ns_sat_time_adaptive22 as prev
import ns_sat_adaptive_decomposition18 as old

SCOPE="R3_RESOLVENT_DUHAMEL_CONDITIONAL"
SOURCE="7839d42dbd4a05ef01bdafa696cba99003e9f250"
g,lg,require,R=prev.g,prev.lg,prev.require,nl.R

def bounds(atoms,pairs,mask,T):
    # The first-stage time origin is fixed at zero. No reset at handoff.
    ids=[i for i in range(len(atoms)) if mask&(1<<i)]
    n=len(atoms);heat=prev.stage(atoms,pairs,mask,Q(0),T,Q(0),Q(1,2),Q(1,2))
    J,F,V=map(Q,(heat["J"],heat["F"],heat["V"]))
    forcing=[]
    for i in ids:
        for k in ids:
            p=pairs[i*n+k];a,b=atoms[i],atoms[k]
            lam=Q(p["rate"]);f=Q(p["F"])
            lo=max(Q(0),a["L"]-b["U"],b["L"]-a["U"])
            hi=a["U"]+b["U"]
            mass=f*(1 if T is None else min(Q(1),lam*T))
            forcing.append(dict(i=i,k=k,rate=str(lam),full_F=str(f),stage_F=str(mass),
                                low=str(lo),high=str(hi)))
    require(sum((Q(p["stage_F"]) for p in forcing),Q(0))==F,"incomplete forcing")
    entries=[]
    for i in ids:
        a=atoms[i];L=a["L"];alpha=L*L;M=a["m"]*L
        for p in forcing:
            lam,f,lo,hi=map(Q,(p["rate"],p["full_F"],p["low"],p["high"]))
            k=min(hi,max(lo,L));res=k/(alpha+k*k)
            val=M*f*lam/(alpha+lam)*res
            if T is not None:
                val*=min(Q(1),(alpha+lam)*T)*min(Q(1),(alpha+hi*hi)*T)
                val=min(val,M*hi*f*lam*T*T/2)
            entries.append(dict(atom=i,source_i=p["i"],source_k=p["k"],
                    maximizer=str(k),resolvent=str(res),cross=str(val)))
    Csum=sum((Q(e["cross"]) for e in entries),Q(0))
    rt,ex=nl.root_cap(J/2);C=min(Csum,F*rt)
    U=F*F/2
    if T is not None:
        slope=sum((Q(p["high"])*Q(p["full_F"])*Q(p["rate"]) for p in forcing),Q(0))
        cap=sum((Q(p["high"])*Q(p["stage_F"]) for p in forcing),Q(0))
        U=min(U,slope*slope*T**3/3,cap*cap*T)
    j1=J+2*C+U;f1=C+U/2;v1=V+F
    r2,e2=nl.root_cap(j1/2);c2=f1*r2;u2=f1*f1/2
    levels=[dict(J=str(J),F=str(F),V=str(V),removed=str(Q(0))),
            dict(J=str(j1),F=str(f1),V=str(v1),removed=str(F)),
            dict(J=str(j1+2*c2+u2),F=str(c2+u2/2),V=str(v1+f1),removed=str(F+f1))]
    return dict(mask=mask,end=None if T is None else str(T),forcing=forcing,entries=entries,
        root=str(rt),root_exponent=ex,cross_sum=str(Csum),cross=str(C),difference_L2=str(U),
        second_root=str(r2),second_exponent=e2,levels=levels)

def audit_bounds(atoms,pairs,mask,T,row):
    require(row["mask"]==mask and row["end"]==(None if T is None else str(T)),"block identity")
    ids=[i for i in range(len(atoms)) if (mask>>i)&1];n=len(atoms)
    ledger=[(i,k) for i in ids for k in ids]
    require(len(row["forcing"])==len(ledger),"missing forcing")
    J=F=V=Q(0);S=K=Q(0)
    for (i,k),p in zip(ledger,row["forcing"]):
        a,b=atoms[i],atoms[k];r=pairs[i*n+k]
        rate=a["L"]**2+b["L"]**2;f=Q(r["F"])
        lo=max(Q(0),max(a["L"],b["L"])-min(a["U"],b["U"]))
        # The preceding max expression is equivalent to the two-sided
        # lower support bound because each U is at least its own L.
        hi=a["U"]+b["U"];w=Q(1) if T is None else min(Q(1),rate*T)
        require((p["i"],p["k"])==(i,k) and tuple(Q(p[z]) for z in
            ("rate","full_F","stage_F","low","high"))==(rate,f,f*w,lo,hi),"forcing drift")
        require(Q(r["rate"])==rate,"foreign rate")
        J+=Q(r["J"])*w;F+=f*w;S+=hi*f*rate;K+=hi*f*w
    for i in ids:
        a=atoms[i];V+=a["m"]*(1 if T is None else min(Q(1),a["U"]**2*T))
    require(len(row["entries"])==len(ids)*len(ledger),"missing cross term")
    Csum=Q(0);pos=0
    for i in ids:
        a=atoms[i];L=a["L"];alpha=L*L;M=a["m"]*L
        for p in row["forcing"]:
            z=row["entries"][pos];pos+=1
            lo,hi,lam,f=map(Q,(p["low"],p["high"],p["rate"],p["full_F"]))
            k=lo if L<lo else hi if L>hi else L
            res=1/(k+alpha/k)
            val=M*f*res/(1+alpha/lam)
            if T is not None:
                val=min(val*min(Q(1),(lam+alpha)*T)*min(Q(1),(hi*hi+alpha)*T),
                        M*hi*f*lam*T**2/2)
            require((z["atom"],z["source_i"],z["source_k"])==(i,p["i"],p["k"])
                and tuple(Q(z[s]) for s in ("maximizer","resolvent","cross"))==(k,res,val),"resolvent drift")
            Csum+=val
    rt=Q(row["root"]);nl.check_root(J/2,rt,row["root_exponent"]);C=min(Csum,F*rt)
    U=F**2/2 if T is None else min(F**2/2,S**2*T**3/3,K**2*T)
    require(tuple(Q(row[z]) for z in ("cross_sum","cross","difference_L2"))==(Csum,C,U),"cross/self bound drift")
    j1=J+2*C+U;f1=C+U/2;v1=V+F
    rt2=Q(row["second_root"]);nl.check_root(j1/2,rt2,row["second_exponent"])
    require(len(row["levels"])==3,"missing level")
    expected=((J,F,V,Q(0)),(j1,f1,v1,F),
              (j1+f1*(2*rt2+f1/2),f1*(rt2+f1/4),v1+f1,F+f1))
    for z,vals in zip(row["levels"],expected):
        require(tuple(Q(z[s]) for s in ("J","F","V","removed"))==vals,"nonlinear level drift")
    return expected

def evaluate(atoms,tau,pairs,spec,level,block):
    mode,m,m2,T,b,a,b2,a2=spec
    J,F,V,removed=map(Q,(block["levels"][level][s] for s in ("J","F","V","removed")))
    eps=prev.initial_error(atoms,tau,m);c=1-b/2-a
    H=J/(4*a) if m else Q(0);B=prev.exp_growth(H)
    X=None if B is None else B*(eps+F);first_ok=X is not None and X<b
    valid=first_ok;tail=None;delta=eps2=None
    I=X/c if valid else Q(0);L=V+I if valid else Q(0)
    if mode=="handoff":
        delta=prev.dropped(atoms,m,m2,T)
        if valid:
            eps2=X+delta+removed
            tail=prev.stage(atoms,pairs,m2,T,None,eps2,b2,a2);valid=tail["admitted"]
            if valid:I+=Q(tail["Y"]);L+=Q(tail["V"])+Q(tail["Y"])
    return dict(scope=SCOPE,level=level,mode=mode,first=dict(Xstar=None if X is None else str(X),
        H=str(H),B=None if B is None else str(B),c=str(c),admitted=first_ok),
        dropped_cap=None if delta is None else str(delta),
        removed_correction_cap=str(removed),carried_epsilon=None if eps2 is None else str(eps2),
        second=tail,admitted=valid,clock=str(L) if valid else None,
        curl_error_clock=str(I) if valid else None,status="ADMITTED_CONDITIONAL" if valid else "UNKNOWN_CATALOG")

def audit_eval(atoms,tau,pairs,spec,level,vals,r):
    mode,m,m2,T,b,a,b2,a2=spec
    require((r["scope"],r["level"],r["mode"])==(SCOPE,level,mode),"foreign reference")
    J,F,V,removed=vals[level];c=(2-b-2*a)/2
    require(c>0 and (a>0 or m==0),"invalid dissipation")
    eps=tau+sum((x["m"] for i,x in enumerate(atoms) if not (m>>i)&1),Q(0))
    H=J/(4*a) if m else Q(0);k=H//prev.K
    B=None if k>4096 else Q(100*2**k)/(100-100*H+69*k)
    X=None if B is None else B*(eps+F);ok=X is not None and X<b
    z=r["first"]
    require(Q(z["H"])==H and Q(z["c"])==c and z["B"]==(None if B is None else str(B))
        and z["Xstar"]==(None if X is None else str(X)) and z["admitted"] is ok,"strict bootstrap drift")
    require(Q(r["removed_correction_cap"])==removed,"lost correction")
    I=X/c if ok else Q(0);L=V+I if ok else Q(0)
    if mode=="handoff":
        require(m2&m==m2,"reference addition")
        delta=Q(0)
        for i,x in enumerate(atoms):
            if (m^m2)&(1<<i):
                z=x["L"]**2*T;delta+=x["m"]*min(Q(1,2**min(512,z//1)),2/(2+2*z+z*z))
        require(Q(r["dropped_cap"])==delta,"lost heat mass")
        if ok:
            incoming=X+delta+removed
            require(Q(r["carried_epsilon"])==incoming and r["second"] is not None,"reset error")
            ok=prev.audit_stage(atoms,pairs,r["second"],m2,T,None,incoming,b2,a2)
            if ok:I+=Q(r["second"]["Y"]);L+=Q(r["second"]["V"])+Q(r["second"]["Y"])
        else:require(r["second"] is None and r["carried_epsilon"] is None,"failed stage advanced")
    else:require(all(r[z] is None for z in ("second","carried_epsilon","dropped_cap")),"unexpected handoff")
    require(r["admitted"] is ok and r["clock"]==(str(L) if ok else None)
        and r["curl_error_clock"]==(str(I) if ok else None)
        and r["status"]==("ADMITTED_CONDITIONAL" if ok else "UNKNOWN_CATALOG"),"clock drift")
    return ok

def graph(out,t,r,source,seconds):
    out.mkdir();I=Q(r["curl_error_clock"]);L=Q(r["clock"]);V=L-I
    base=[R(I=1),R(V=1),R(P=1),R(N=1),R(DH=1),R(I=-1,constant=I),R(V=-1,constant=V),
          R(I=1,V=1,P=-1),R(I=1,N=-1),R(P=2,DH=-1)]
    nodes=[("gradient_clock",base,R(P=-1,constant=L),"ENTAILED_SCOPED"),
        ("curl_error",base,R(N=-1,constant=I),"ENTAILED_SCOPED"),
        ("enstrophy_cap",base,R(DH=-1,constant=2*L),"ENTAILED_SCOPED"),
        ("missing_error",[x for i,x in enumerate(base) if i!=5],R(N=-1,constant=I),"UNKNOWN_NOT_ENTAILED")]
    if r["second"]:
        x=Q(r["first"]["Xstar"]);d=Q(r["dropped_cap"]);h=Q(r["removed_correction_cap"]);e=Q(r["carried_epsilon"])
        b=[R(s=1),R(e=1),R(h=1),R(z=1),R(s=-1,constant=x),R(e=-1,constant=d),
           R(h=-1,constant=h),R(s=1,e=1,h=1,z=-1)]
        nodes.extend([("handoff",b,R(z=-1,constant=e),"ENTAILED_SCOPED"),
            ("missing_correction",[v for i,v in enumerate(b) if i!=6],R(z=-1,constant=e),"UNKNOWN_NOT_ENTAILED")])
    receipts=[]
    for name,premises,claim,want in nodes:
        msg=dict(schema="DRNAS_NS_RESOLVENT26_PROOF",scope=SCOPE,descriptor_scope=t["scope"],
            case=t["case"],source=source,node=name,
            analytic_premises="finite full-space Picard residual; frequency-resolved heat resolvent; complete carried error; continuation",
            rows=old.pc.canonical_rows(premises),claim=old.pc.canonical_rows([claim])[0])
        value=lg.emit(out,name,msg,premises,claim,want,seconds)
        require((value is not None)==(want=="ENTAILED_SCOPED"),"graph export")
        try:lg.replay(out,name,dict(msg,scope="T3"),premises,claim,want)
        except ValueError:pass
        else:raise ValueError("foreign graph scope")
        receipts.append(dict(node=name,verdict=want))
    return dict(entailed=sum(x["verdict"]=="ENTAILED_SCOPED" for x in receipts),
        unknown=sum(x["verdict"]=="UNKNOWN_NOT_ENTAILED" for x in receipts),relations=receipts)

def run_case(out,t,seconds):
    out.mkdir();g.dump(out/"target.json",t);t=lg.read(out/"target.json")
    atoms,tau,raw,pairs=prev.source_pairs(t)
    g.dump(out/"source_pairs.json",raw);g.dump(out/"sym_pairs.json",pairs)
    require(lg.read(out/"source_pairs.json")==raw and lg.read(out/"sym_pairs.json")==pairs,"source drift")
    pairs=lg.read(out/"sym_pairs.json");indices=list(nl.specs(atoms))
    keys=list(dict.fromkeys((s[1],s[3]) for s,l in indices))
    blocks=[bounds(atoms,pairs,m,T) for m,T in keys]
    g.dump(out/"blocks.json",blocks);blocks=lg.read(out/"blocks.json")
    vals=[audit_bounds(atoms,pairs,m,T,z) for (m,T),z in zip(keys,blocks)]
    pos={k:i for i,k in enumerate(keys)}
    rows=[]
    for s,l in indices:
        k=pos[(s[1],s[3])];p=nl.candidate(atoms,tau,pairs,s,l)
        rows.append(dict(block=k,baseline=p,refined=evaluate(atoms,tau,pairs,s,l,blocks[k])))
    g.dump(out/"candidates.json",rows);rows=lg.read(out/"candidates.json")
    require(len(rows)==len(indices),"lost schedule")
    base=set();new=set()
    for i,(r,(s,l)) in enumerate(zip(rows,indices),1):
        k=pos[(s[1],s[3])];require(r["block"]==k,"block binding")
        if nl.audit(atoms,tau,pairs,s,l,r["baseline"]):base.add(i)
        if audit_eval(atoms,tau,pairs,s,l,vals[k],r["refined"]):new.add(i)
        if l==0:
            require(r["baseline"]["admitted"]==r["refined"]["admitted"] and
                    r["baseline"]["clock"]==r["refined"]["clock"],"level-zero regression")
        require(all(a<=Q(r["baseline"]["first"][k]) for a,k in zip(vals[k][l][:3],("J","F","V"))),"bound regression")
    require(base<=new,"lost admission")
    decisions=[];chosen={}
    for tag,pool,key in (("parent",base,"baseline"),("resolvent",new,"refined")):
        old.native(out,tag+"_admission",rows,pool,decisions)
        if pool:
            score=lambda i:(-Q(rows[i-1][key]["clock"]),-i)
            best=max(pool,key=score);require(old.native(out,tag+"_best",rows,{best},decisions)==best,"native choice")
            old.native(out,tag+"_better",rows,{i for i in pool if score(i)>score(best)},decisions)
            chosen[tag]=best
    g.dump(out/"decisions.json",decisions)
    source=dict(source_revision=lg.git_head(old.ROOT),target_sha256=lg.sha(out/"target.json"),
        source_pairs_sha256=lg.sha(out/"source_pairs.json"),sym_pairs_sha256=lg.sha(out/"sym_pairs.json"),
        blocks_sha256=lg.sha(out/"blocks.json"),candidates_sha256=lg.sha(out/"candidates.json"),
        decisions_sha256=lg.sha(out/"decisions.json"),consumer_sha256=lg.sha(Path(__file__)))
    G=None;tamper=0
    if "resolvent" in chosen:
        i=chosen["resolvent"];G=graph(out/"graph",t,rows[i-1]["refined"],dict(source,selected_index=i),seconds)
    k=next((k for k,z in enumerate(blocks) if z["entries"]),None)
    if k is not None:
        z=blocks[k];m,T=keys[k];e=z["entries"][0]
        for bad in (dict(z,entries=z["entries"][:-1]),dict(z,forcing=z["forcing"][:-1]),
                    dict(z,entries=[dict(e,cross=str(Q(e["cross"])+1))]+z["entries"][1:]),
                    dict(z,difference_L2=str(Q(z["difference_L2"])+1))):
            try:audit_bounds(atoms,pairs,m,T,bad)
            except ValueError:tamper+=1
            else:raise ValueError("tamper accepted")
    i=next((i for i in sorted(new) if rows[i-1]["refined"]["second"] and rows[i-1]["refined"]["level"]>0),None)
    if i:
        r=rows[i-1]["refined"];s,l=indices[i-1];v=vals[rows[i-1]["block"]]
        for bad in (dict(r,scope="T3"),dict(r,carried_epsilon=str(Q(r["carried_epsilon"])+1)),
                    dict(r,removed_correction_cap=str(Q(r["removed_correction_cap"])+1))):
            try:audit_eval(atoms,tau,pairs,s,l,v,bad)
            except ValueError:tamper+=1
            else:raise ValueError("tampered handoff")
    before=rows[chosen["parent"]-1]["baseline"]["clock"] if "parent" in chosen else None
    after=rows[chosen["resolvent"]-1]["refined"]["clock"] if "resolvent" in chosen else None
    result=dict(case=t["case"],scope=SCOPE,candidates=len(rows),baseline_admitted=len(base),
        refined_admitted=len(new),new_admitted_rows=len(new-base),baseline_clock=before,best_clock=after,
        relative_gain=None if before is None else str(1-Q(after)/Q(before)),
        best_level=None if after is None else rows[chosen["resolvent"]-1]["refined"]["level"],
        tightened_blocks=sum(Q(z["cross"])<Q(z["levels"][0]["F"])*Q(z["root"]) for z in blocks),
        native_sat=sum(x["status"]=="SAT" for x in decisions),native_unsat=sum(x["status"]=="UNSAT" for x in decisions),
        graph=G,tamper_controls=tamper,source=source,registered_nhc_certificate=False,universal_regularity="UNKNOWN")
    g.dump(out/"summary.json",result);print("NS_ORCH26_R3",json.dumps(dict(result,source=None,graph=None)),flush=True);return result

def main():
    if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(100000)
    nl.check_symbols();p=argparse.ArgumentParser(description=__doc__);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--seconds",type=float,default=10);a=p.parse_args()
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    results=[run_case(out/("case_%02d"%i),t,a.seconds) for i,t in enumerate(prev.targets())]
    require(sum(bool(r["baseline_admitted"]) for r in results)==8,"ORCH23 baseline regression")
    summary=dict(scope=SCOPE,cases=len(results),candidates=sum(r["candidates"] for r in results),
        baseline_admitted_cases=sum(bool(r["baseline_admitted"]) for r in results),
        refined_admitted_cases=sum(bool(r["refined_admitted"]) for r in results),
        new_admitted_rows=sum(r["new_admitted_rows"] for r in results),
        improved_clock_cases=sum(r["relative_gain"] is not None and Q(r["relative_gain"])>0 for r in results),
        tightened_blocks=sum(r["tightened_blocks"] for r in results),tamper_controls=sum(r["tamper_controls"] for r in results),
        native_sat=sum(r["native_sat"] for r in results),native_unsat=sum(r["native_unsat"] for r in results),
        graph_entailments=sum(r["graph"]["entailed"] for r in results if r["graph"]),
        graph_unknown=sum(r["graph"]["unknown"] for r in results if r["graph"]),
        original_unknown_status={r["case"]:"ADMITTED_CONDITIONAL" if r["refined_admitted"] else "UNKNOWN_CATALOG" for r in results if r["case"] in ("strong_broad_overlap","unresolved_remainder")},
        registered_nhc_certificate=False,universal_regularity="UNKNOWN",
        open_obligation="Uniform nonlocal continuation and coverage of arbitrary R3 data; certified reference operator only")
    g.dump(out/"summary.json",dict(summary,results=results));print("NS_ORCH26_SUMMARY",json.dumps(summary),flush=True)

if __name__=="__main__":main()
