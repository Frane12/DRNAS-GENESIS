#!/usr/bin/env python3
"""ORCH17: live ORCH10/12 evidence -> quantitative dynamic strain clock.

All-time estimates are conditional on the packet analytic premises, not
a formal proof or coverage of arbitrary R3 initial data.
"""
import argparse,json,sys,subprocess
from fractions import Fraction as Q
from math import ceil
from pathlib import Path
import ns_sat_relation_gate05 as g
import ns_sat_proof_chain11 as pc
import ns_sat_live_graph12 as lg
ROOT=Path(__file__).resolve().parents[2]
R=g.row
require=lg.require
SCOPE="R3_ORCH10_PACKET_NEIGHBORHOOD_ALL_EXISTING_SMOOTH_INTERVALS"

def replay_live(folder,facts):
    base,nodes,boundary=lg.terms(facts)
    admitted={};hashes={}
    for name,parents,claim in nodes:
        rows=list(base)+[admitted[p] for p in parents]
        msg=lg.typed_message(facts,name,parents,claim,rows)
        admitted[name]=lg.replay(folder,name,msg,rows,claim,"ENTAILED_SCOPED")
        require(admitted[name] is not None,"missing live admission")
        hashes[name]=lg.sha(folder/name/"receipt.json")
    claim=R(True,z=1)
    msg=lg.typed_message(facts,"strict_equality_control",[],claim,boundary)
    require(lg.replay(folder,"strict_equality_control",msg,boundary,claim,"REFUTED_SCOPED") is None,
            "source boundary incorrectly exported")
    hashes["strict_equality_control"]=lg.sha(folder/"strict_equality_control/receipt.json")
    return hashes

def derive(facts,row,hashes):
    p9=row["parent"];p8=p9["parent"]
    eps,W,a,b,B=(Q(facts[k]) for k in ("epsilon","W","a","b","B"))
    m=list(map(Q,p8["amplitudes"]));axes=p8["axes"];n=len(m)
    j=facts["j"];gap=facts["gap"];A=1+Q(1,2**(2*j))
    require(n>0 and len(axes)==n and p8["nu"]=="1" and all(v>0 for v in m),
            "unsupported packet parameters")
    require((j,gap,facts["param"])==(p8["j"],p8["gap"],p8["param"]),"foreign catalog row")
    require((Q(row["epsilon"]),Q(row["W"]),Q(p8["a"]),Q(p8["b"]),2**p9["power"])==
            (eps,W,a,b,B),"source row constants drift")
    require(row["polarizations"]==facts["polarizations"] and len(row["polarizations"])==n,
            "source polarization drift")
    # Independent normalized scale ratios give all pair heat products.
    J=Q(0);F=Q(0);weighted=Q(0)
    for i in range(n):
        pol=row["polarizations"][i]
        require(pol!=axes[i] and 0<=pol<3,"longitudinal polarization")
        chosen=[o for o in row["options"] if o["i"]==i and o["pol"]==pol]
        require(len(chosen)==1 and len(chosen[0]["entries"])==n,"incomplete chosen pair ledger")
        for k,r in enumerate(chosen[0]["entries"]):
            require((r["i"],r["k"])==(i,k),"ordered pair mismatch")
            scale=2**(gap*abs(i-k))
            J+=m[i]*m[k]*A*A*Q(scale,1+scale*scale)
            f=Q(r["F"]);weight=Q(r["weight"])
            require(f>=0 and 0<weight<=1 and Q(r["weighted"])==f*weight,"weighted pair drift")
            F+=f;weighted+=f*weight
    require(J==Q(p8["J"])==Q(p9["J"]) and F==Q(row["F"]) and weighted==W and W<=F,
            "complete residual/heat ledger drift")
    c=1-b-a;Xstar=B*(eps+W)
    require(a>0 and b>0 and c>0 and 0<Xstar<b and b-Xstar==Q(facts["margin"]),
            "strict bootstrap/dissipation failed")
    # ORCH10's outward B is replayed by its source auditor. The inequality
    # X'+cY<=CX+r can be integrated in two different ways:
    # (1) integrating factor, c int exp(-H)Y <= eps+W, exp(-H)>=1/B;
    # (2) ordinary integration, c int Y <= eps+F+(J/a)Xstar.
    Yw=Xstar/c
    Yu=(eps+F+(J/a)*Xstar)/c
    Y=min(Yw,Yu)
    # Exact heat identity int_0^infty X1(v_i) = Xminus1(v_i(0))
    # for nu=1. The source packet support has |xi|>=L_i and
    # mass m_i*L_i, polarization norm <=A. Triangle over packets.
    V=A*sum(m)
    clock=V+Y
    coarse=V+b/c
    require(0<Y<=Yw<b/c and clock<coarse,"quantitative clock not strict")
    # exp(2*clock)<=2^k since ln(2)>2/3. Do not materialize 2^k.
    k=ceil(3*clock)
    require(Q(2,3)*k>=2*clock and k>=0,"outward enstrophy exponent")
    return dict(scope=SCOPE,source=facts,source_live_receipt_hashes=hashes,
        analytical_status="CONDITIONAL_ON_ORCH07_10_ANALYTIC_PREMISES_PENDING_REVIEW",
        amplitudes=list(map(str,m)),axes=axes,polarizations=row["polarizations"],
        nu="1",A=str(A),epsilon=str(eps),F=str(F),W=str(W),J=str(J),J_over_a=str(J/a),
        B=str(B),b=str(b),a=str(a),dissipation=str(c),Xstar=str(Xstar),
        weighted_error_clock=str(Yw),ordinary_error_clock=str(Yu),error_clock=str(Y),
        reference_clock=str(V),dynamic_clock_upper=str(clock),coarse_clock_upper=str(coarse),
        log_enstrophy_upper=str(2*clock),enstrophy_dyadic_exponent=k)

def graph(out,f,seconds):
    out.mkdir()
    eps,W,F,xstar,c,B,j,V,Yw,Yu,Y,clock=(Q(f[k]) for k in (
      "epsilon","W","F","Xstar","dissipation","B","J_over_a","reference_clock",
      "weighted_error_clock","ordinary_error_clock","error_clock","dynamic_clock_upper"))
    sem={
       "s":"initial Xminus1 error","h":"weighted residual integral",
       "z":"unweighted residual integral","e":"supremum Xminus1 error",
       "I":"integral X1 error","V":"integral X1 heat reference",
       "P":"integral X1 full velocity","N":"integral K(t) Z(t)",
       "net":"integral positive normalized enstrophy surplus",
       "DH":"log of (1+Z(T))/(1+Z(0))",
       "ELT":"integral exp(-H) X1 error","DL":"terminal exp(-H) Xminus1 error",
       "EHT":"integral C(t) Xminus1 error"
    }
    common=[R(**{key:1}) for key in ("s","h","z","e","I","V","P","N","net","ELT","DL","EHT")]
    common += [R(s=-1,constant=eps),R(h=-1,constant=W),R(z=-1,constant=F),
        R(e=-1,constant=xstar),R(e=j,EHT=-1),R(ELT=1,I=-1/B),
        R(I=1,V=1,P=-1),R(P=1,N=-1),R(N=2,net=-1),R(net=1,DH=-1)]
    ref=[R(V=-1,constant=V)]
    weighted=[R(s=1,h=1,DL=-1,ELT=-c)]
    ordinary=[R(s=1,z=1,EHT=1,I=-c)]
    bases={"weighted":common+ref+weighted,"ordinary":common+ref+ordinary,
           "full":common+ref+weighted+ordinary,
           "no_dissipation":common+ref,"no_reference":common+weighted+ordinary}
    nodes=(
      ("weighted_error_clock","weighted",(),R(I=-1,constant=Yw),"ENTAILED_SCOPED"),
      ("ordinary_error_clock","ordinary",(),R(I=-1,constant=Yu),"ENTAILED_SCOPED"),
      ("best_error_clock","full",("weighted_error_clock","ordinary_error_clock"),R(I=-1,constant=Y),"ENTAILED_SCOPED"),
      ("heat_reference_clock","full",(),R(V=-1,constant=V),"ENTAILED_SCOPED"),
      ("full_gradient_clock","full",("best_error_clock","heat_reference_clock"),R(P=-1,constant=clock),"ENTAILED_SCOPED"),
      ("dynamic_weighted_clock","full",("full_gradient_clock",),R(N=-1,constant=clock),"ENTAILED_SCOPED"),
      ("positive_surplus_clock","full",("dynamic_weighted_clock",),R(net=-1,constant=2*clock),"ENTAILED_SCOPED"),
      ("log_enstrophy_cap","full",("positive_surplus_clock",),R(DH=-1,constant=2*clock),"ENTAILED_SCOPED"),
      ("missing_dissipation_clock","no_dissipation",(),R(I=-1,constant=Y),"UNKNOWN_NOT_ENTAILED"),
      ("missing_reference_clock","no_reference",(),R(P=-1,constant=clock),"UNKNOWN_NOT_ENTAILED"),
    )
    receipts={};results=[];failures=[];blocked=[]
    for name,mode,parents,claim,want in nodes:
        if any(p not in receipts or receipts[p][3]!="ENTAILED_SCOPED" for p in parents):
            blocked.append(name);continue
        try:
            rows=list(bases[mode])
            for parent in parents:
                pm,pr,cclaim,expected,pbase=receipts[parent]
                # The importing context must contain the parent's original
                # analytic premises. Parent conclusions are replayed, never
                # imported on the strength of the receipt flag alone.
                require(set(pbase)<=set(bases[mode]),"parent analytic premise dropped")
                rows.append(lg.replay(out,parent,pm,pr,cclaim,expected))
            msg={"schema":"DRNAS_NS_DYNAMIC_CLOCK17","scope":SCOPE,"node":name,
                 "source_facts":f,"semantics":sem,"premise_set":mode,
                 "parents":list(parents),"parent_receipts":{p:lg.sha(out/p/"receipt.json") for p in parents},
                 "analytic_bridge":"K=X1(u)/(1+Z); lambda2+<=X1(u); Betchov; weighted Fourier inequality and heat identity",
                 "consumer_revision":lg.git_head(ROOT),"consumer_sha256":lg.sha(Path(__file__)),
                 "rows":pc.canonical_rows(rows),"claim":pc.canonical_rows([claim])[0]}
            result=lg.emit(out,name,msg,rows,claim,want,seconds)
            receipts[name]=(msg,rows,claim,want,bases[mode])
            results.append(dict(node=name,verdict=want,export=result is not None))
        except (ValueError,KeyError,OSError,RuntimeError,AssertionError,subprocess.SubprocessError) as err:
            failures.append(dict(node=name,reason=str(err)))
    rejected=0
    if "log_enstrophy_cap" in receipts:
        msg,rows,claim,want,_=receipts["log_enstrophy_cap"]
        for bad in (dict(msg,scope="T3"),
                    dict(msg,premise_set="no_dissipation"),
                    dict(msg,parent_receipts={}),
                    dict(msg,source_facts=dict(f,source=dict(f["source"],case="foreign")))):
            try:lg.replay(out,"log_enstrophy_cap",bad,rows,claim,want)
            except ValueError:rejected+=1
            else:raise ValueError("foreign/strengthened message accepted")
    return dict(relations=results,failures=failures,blocked=blocked,
        foreign_imports_rejected=rejected,entailed=sum(r["export"] for r in results),
        unknown=sum(r["verdict"]=="UNKNOWN_NOT_ENTAILED" for r in results))

def main():
    if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(100000)
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--orchestrator-dir",type=Path,required=True)
    p.add_argument("--worker",type=Path,required=True)
    p.add_argument("--live-graph",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--seconds",type=float,default=10)
    a=p.parse_args()
    root=a.orchestrator_dir.resolve();worker=a.worker.resolve();out=a.out.resolve()
    live=a.live_graph.resolve();out.mkdir(parents=True,exist_ok=False)
    ledger,evidence=lg.artifact_ledger(root,worker)
    sys.path.insert(0,str(worker/"research/challenges"))
    import ns_sat_r3_polarized10 as producer
    require(Path(producer.__file__).resolve().is_relative_to(worker),"foreign arithmetic replay module")
    cases=producer.geo.GROUPS[lg.GROUPS[ledger["worker"]]]
    results=[];failures=[]
    for name in cases:
        try:
            folder=root/"worker-evidence/ns_r3_polarized10_results"/name
            # Reconstruct the live source, including original native
            # selection/optimality proof; do not trust ORCH12 summary.
            source=lg.replay_case(root,folder,name,producer,evidence)
            hashes=replay_live(live/name,source)
            row=lg.read(folder/"candidates.json")["rows"][source["candidate_index"]-1]
            f=derive(source,row,hashes)
            graph_result=graph(out/name,f,a.seconds)
            brief=dict(case=name,source_decisions_replayed=source["source_decisions_replayed"],
                source_live_receipts_replayed=len(hashes),reference_clock=f["reference_clock"],
                error_clock=f["error_clock"],weighted_error_clock=f["weighted_error_clock"],
                ordinary_error_clock=f["ordinary_error_clock"],dynamic_clock_upper=f["dynamic_clock_upper"],
                coarse_clock_upper=f["coarse_clock_upper"],enstrophy_dyadic_exponent=f["enstrophy_dyadic_exponent"],
                **graph_result,scope=SCOPE,universal_regularity="UNKNOWN")
            results.append(dict(brief,source_facts=f))
            print("NS_ORCH17_CASE",json.dumps(brief),flush=True)
            if graph_result["failures"] or graph_result["blocked"] or graph_result["entailed"]!=8 or graph_result["unknown"]!=2 or graph_result["foreign_imports_rejected"]!=4:
                failures.append(dict(case=name,reason="incomplete dynamic clock graph"))
        except (ValueError,KeyError,StopIteration,OSError,RuntimeError,AssertionError,subprocess.SubprocessError) as err:
            failures.append(dict(case=name,reason=type(err).__name__+": "+str(err)))
    summary=dict(route=ledger["worker"],cases=len(cases),completed=len(results),
        entailed=sum(r["entailed"] for r in results),unknown=sum(r["unknown"] for r in results),
        source_native_decisions_replayed=sum(r["source_decisions_replayed"] for r in results),
        source_live_receipts_replayed=sum(r["source_live_receipts_replayed"] for r in results),
        foreign_imports_rejected=sum(r["foreign_imports_rejected"] for r in results),
        failures=failures,scope=SCOPE,
        open_obligation="Construct controlling reference or new time-integral bound for arbitrary admissible R3 data; existing packet coverage is restricted",
        registered_nhc_certificate=False,universal_regularity="UNKNOWN")
    g.dump(out/"summary.json",dict(summary,results=results))
    print("NS_ORCH17_SUMMARY",json.dumps(summary),flush=True)
    if failures:raise RuntimeError("dynamic clock proof graph incomplete; preserve independent results")
if __name__=="__main__":main()
