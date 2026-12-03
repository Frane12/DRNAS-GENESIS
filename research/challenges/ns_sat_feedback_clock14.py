#!/usr/bin/env python3
"""ORCH14: actual IRS endpoint + energy-clock feedback obstruction/criterion.

All PDE implications are conditional on the source enclosure and smooth
periodic solution. Exact initial witnesses are not imported as a different
datum's temporal bounds. No finite search is a whole-space theorem.
"""
import json,subprocess,sys
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
import ns_sat_relation_gate05 as g
import ns_sat_proof_chain11 as pc
import ns_sat_live_graph12 as lg
import ns_sat_realizability03 as ex

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
R=g.row
require=lg.require
sha=lg.sha
read=lg.read
KAPPA=Q(1,100)

def field_from_state(state):
    u=({},{},{})
    for (k,phase),v in state.items():
        require(phase in (0,1) and any(k) and sum(x*y for x,y in zip(k,v))==0,
                "unexpected Fourier normalization")
        for j,c in enumerate(v):
            if c:
                a=(Q(c),Q(0)) if phase==0 else (Q(0),Q(c))
                u[j][k]=ex.add(u[j].get(k,ex.ZERO),a)
    return tuple({k:v for k,v in p.items() if v!=ex.ZERO} for p in u)

def initial_budget(state):
    u=field_from_state(state)
    audit=ex.audit(u)
    energy=ex.inner(u,u)/2
    enstrophy=ex.inner(ex.curl(u),ex.curl(u))/2
    # The source phase representation has two signed copies of each mode.
    require(2*energy==sum((sum(Q(x)**2 for x in v) for v in state.values()),Q(0)),
            "Parseval energy normalization mismatch")
    require(Q(audit["E_dot"])==-2*enstrophy,"energy/vorticity identity mismatch")
    return dict(E0=str(energy),Z0=str(enstrophy),initial_field=ex.serial(u),
                initial_energy_rate=audit["E_dot"],initial_enstrophy_rate=audit["Z_dot"],
                initial_stretch=audit["stretch_integral"],
                initial_dissipation=audit["enstrophy_dissipation"],
                initial_high_transfer=audit["high_transfer"])

def endpoint_budget(initial,state,error,norm_upper):
    # The actual state is the rational, rounded IRS endpoint reference.
    # Error is a gradient-seminorm bound. The zero-mean periodic Poincare
    # inequality with first frequency 1 gives the L2 error <= this bound.
    require(error>=0 and norm_upper>=0,"negative endpoint bound")
    for (k,p),v in state.items():
        require(any(k) and p in (0,1) and sum(a*b for a,b in zip(k,v))==0,
                "non-solenoidal/nonzero-mean endpoint reference")
    norm2=sum((sum(Q(x)**2 for x in v) for v in state.values()),Q(0))
    scale=10**14
    lo=Q(isqrt(norm2.numerator*scale**2//norm2.denominator),scale)
    require(lo**2<=norm2<(lo+Q(1,scale))**2,"sqrt interval replay")
    Elo=max(Q(0),lo-error)**2/2
    E0=Q(initial["E0"])
    require(Elo<=E0,"energy lower bound contradicts energy identity")
    return dict(initial,reference_L2_squared=str(norm2),reference_L2_lower=str(lo),
                endpoint_energy_lower=str(Elo),endpoint_Z_upper=str(norm_upper**2/2),
                energy_clock_upper=str((E0-Elo)/2),coarse_energy_clock_upper=str(E0/2),
                scope="volume-normalized mean-zero T3; U=u/nu, tau=nu*t; source enclosure conditional")

def replay_temporal(graph,facts):
    """Reconstruct the exact ORCH13 messages, not just its summary flags."""
    require(facts["scope"]=="T3_IRS37_SPECIFIED_DATUM_H1_PREFIX","foreign temporal domain")
    ep,err,ref,upper,tail=(Q(facts[k]) for k in
                           ("endpoint","error_upper","reference_upper","norm_upper","tail_quantity"))
    base=g.eq(s=1,constant=-ep)+g.eq(h=1,constant=-err)+g.eq(z=1,constant=-ref)+g.eq(I=1,constant=-tail)
    base += [R(e=1),R(e=-1,h=1,z=1)]
    semantics={"s":facts["clock"],"h":"carried error upper bound","z":"reference norm upper bound",
               "e":facts["norm"],"I":"source sufficient tail-test quantity"}
    nodes=(("prefix_endpoint_nonnegative",(),R(s=1)),
           ("carried_error_nonnegative",("prefix_endpoint_nonnegative",),R(h=1)),
           ("reference_plus_error_cap",("carried_error_nonnegative",),R(e=-1,constant=upper)))
    admitted={}
    for name,parents,claim in nodes:
        rows=list(base)+[admitted[p] for p in parents]
        msg={"schema":"DRNAS_NS_TEMPORAL_AFFINE_V1","source_facts":facts,"node":name,
             "parents":list(parents),"scope":facts["scope"],"semantics":semantics,
             "consumer_revision":lg.git_head(ROOT),
             "consumer_sha256":sha(HERE/"ns_sat_temporal_graph13.py"),
             "rows":pc.canonical_rows(rows),"claim":pc.canonical_rows([claim])[0]}
        admitted[name]=lg.replay(graph,name,msg,rows,claim,"ENTAILED_SCOPED")
    require(upper==err+ref and upper>=0,"temporal cap arithmetic")
    return {"temporal_receipt_sha256":sha(graph/"reference_plus_error_cap/receipt.json"),
            "temporal_relations_replayed":len(admitted)}

def energy_graph(out,facts,source,seconds):
    out.mkdir()
    f=facts["energy_feedback"]
    E0,Z0,Elo,Zcap,clock=(Q(f[k]) for k in
        ("E0","Z0","endpoint_energy_lower","endpoint_Z_upper","energy_clock_upper"))
    err=Q(facts["error_upper"]);ref=Q(facts["reference_upper"])
    require(Zcap==(ref+err)**2/2 and clock==(E0-Elo)/2 and 0<=Elo<=E0,
            "feedback source arithmetic drift")
    # s=E0, h=E(T), z=int Z, e=Z(T), I=Z0,
    # V/P=integrals of positive/negative stretching, N=int |grad omega|^2,
    # net=G=int (stretch-dissipation)_+/(1+Z),
    # DH=log((1+Z(T))/(1+Z0)).
    # These are necessary scalar conditions only. We omit the nonlinear
    # log/trajectory relation, so a SAT countermodel need not be a PDE witness.
    base=g.eq(s=1,constant=-E0)+g.eq(I=1,constant=-Z0)
    base += g.eq(h=1,z=2,s=-1)+g.eq(e=1,I=-1,V=-1,P=1,N=1)
    base += [R(h=1,constant=-Elo),R(z=1),R(e=1),R(e=-1,constant=Zcap),R(e=1,h=-1),
             R(V=1),R(P=1),R(N=1),R(net=1),R(V=1,net=-1),R(net=1,DH=-1)]
    semantics={"s":"initial kinetic energy E0","h":"endpoint energy","z":"integral of enstrophy",
      "e":"endpoint enstrophy","I":"initial enstrophy","V":"integral positive stretching",
      "P":"integral negative stretching magnitude","N":"integral enstrophy dissipation",
      "net":"integral positive normalized enstrophy surplus G","DH":"logarithmic enstrophy growth"}
    # A conditional, potentially useful continuation criterion is
    # G <= kappa * integral Z on every existing smooth interval, with a
    # finite kappa independent of the endpoint. Energy identity + log
    # derivative imply 1+Z(T) <= (1+Z0)*exp(kappa*E0/2).
    # It is NOT assumed for the unconditional nodes.
    condition=R(z=KAPPA,net=-1)
    nodes=[
       ("energy_clock_refined",(),(),R(z=-1,constant=clock),"ENTAILED_SCOPED"),
       ("energy_clock_coarse",("energy_clock_refined",),(),R(z=-1,constant=E0/2),"ENTAILED_SCOPED"),
       ("endpoint_enstrophy_cap",(),(),R(e=-1,constant=Zcap),"ENTAILED_SCOPED"),
       ("positive_stretch_control_from_energy",("energy_clock_refined",),(),
        R(V=-1,constant=E0),"UNKNOWN_NOT_ENTAILED"),
       ("feedback_from_energy_alone",("energy_clock_refined",),(),
        condition,"UNKNOWN_NOT_ENTAILED"),
       ("conditional_log_growth_cap",("energy_clock_refined",),(condition,),
        R(DH=-1,constant=KAPPA*clock),"ENTAILED_SCOPED"),
       ("conditional_coarse_log_growth_cap",("energy_clock_coarse",),(condition,),
        R(DH=-1,constant=KAPPA*E0/2),"ENTAILED_SCOPED"),
    ]
    accepted={};records={};results=[];failures=[];blocked=[]
    for name,parents,conditions,claim,want in nodes:
        if any(p not in accepted for p in parents):
            blocked.append(name);continue
        try:
            rows=list(base)+list(conditions)
            for parent in parents:
                pm,pr,c=records[parent]
                rows.append(lg.replay(out,parent,pm,pr,c,"ENTAILED_SCOPED"))
            msg={"schema":"DRNAS_NS_FEEDBACK_CLOCK_V1","source_facts":facts,"source_replay":source,
                 "node":name,"parents":list(parents),"scope":facts["scope"],
                 "semantics":semantics,"extra_assumptions":pc.canonical_rows(conditions),
                 "consumer_revision":lg.git_head(ROOT),"consumer_sha256":sha(Path(__file__)),
                 "rows":pc.canonical_rows(rows),"claim":pc.canonical_rows([claim])[0],
                 "theory_kind":"NECESSARY_AFFINE_RELAXATION_CONDITIONAL_ON_SOURCE"}
            c=lg.emit(out,name,msg,rows,claim,want,seconds)
            results.append({"id":name,"verdict":want,"export":c is not None,
                            "conditional_feedback_assumption":bool(conditions)})
            if c is not None:
                accepted[name]=c;records[name]=(msg,rows,claim)
        except (ValueError,KeyError,OSError,RuntimeError,AssertionError,subprocess.SubprocessError) as err:
            failures.append({"node":name,"reason":str(err)})
    rejected=0
    if "conditional_log_growth_cap" in records:
        msg,rows,claim=records["conditional_log_growth_cap"]
        for bad in (dict(msg,scope="R3"),dict(msg,extra_assumptions=[]),
                    dict(msg,source_facts=dict(facts,case="foreign"))):
            try:lg.replay(out,"conditional_log_growth_cap",bad,rows,claim,"ENTAILED_SCOPED")
            except ValueError:rejected+=1
            else:raise ValueError("foreign/strengthened implication accepted")
    return dict(relations=results,failures=failures,blocked=blocked,foreign_imports_rejected=rejected,
                source_temporal_relations_replayed=source["temporal_relations_replayed"],
                refined_clock_upper=str(clock),coarse_clock_upper=str(E0/2),
                endpoint_energy_lower=str(Elo),endpoint_enstrophy_upper=str(Zcap),
                tested_kappa=str(KAPPA),conditional_log_cap=str(KAPPA*clock),
                unproved_obligation="G(T) <= kappa integral_0^T Z on all smooth intervals with endpoint-independent kappa",
                universal_regularity="UNKNOWN")

def deserialize(serial):
    return tuple({tuple(k):(Q(a),Q(b)) for k,a,b in p} for p in serial)

def witness_row(name,u):
    a=ex.audit(u)
    E=ex.inner(u,u)/2
    Z=ex.inner(ex.curl(u),ex.curl(u))/2
    P,D=Q(a["stretch_integral"]),Q(a["enstrophy_dissipation"])
    require(Z>0 and Q(a["E_dot"])==-2*Z and Q(a["Z_dot"])==P-D,"exact jet balance")
    # This pointwise coefficient tests the sufficient *instantaneous*
    # inequality Z'_+ <= kappa Z(1+Z), not the integrated feedback criterion.
    ratio=max(Q(0),P-D)/(Z*(1+Z))
    return dict(name=name,scope="T3 exact initial jet, nu=1",
                field=ex.serial(u),E=str(E),Z=str(Z),production=str(P),dissipation=str(D),
                Z_dot=str(P-D),high_transfer=a["high_transfer"],kappa_required=str(ratio))

def witness_catalog(out,facts,seconds):
    out.mkdir()
    base=next(u for name,u,_,_ in ex.witness_fields() if name=="two_shell")
    shear=next(u for name,u,_,_ in ex.witness_fields() if name=="shear")
    actual=deserialize(facts["energy_feedback"]["initial_field"])
    rows=[witness_row("actual_IRS_initial",actual),witness_row("shear_control",shear)]
    rows += [witness_row("two_shell_scale_"+str(s),ex.vmul(base,s))
             for s in (Q(1,16),Q(1,4),Q(1,2),Q(1),Q(2),Q(4),Q(-1))]
    path=out/"catalog.json";g.dump(path,rows);rows=read(path)
    for row in rows:
        require(row==witness_row(row["name"],deserialize(row["field"])),"witness archive drift")
    results=[]
    for i,kappa in enumerate((Q(0),KAPPA,Q(1,32),Q(1,8),Q(1))):
        pool={j+1 for j,row in enumerate(rows) if Q(row["kappa_required"])>kappa}
        name="violation_%02d"%i
        src=out/(name+".cnf");cert=out/(name+".cert")
        src.write_text(lg.encode(len(rows),pool))
        run=subprocess.run([sys.executable,str(ROOT/"runtime/core/run.py"),str(src),str(cert),
          "--seconds",str(seconds),"--audit-seconds","15"],text=True,capture_output=True,timeout=seconds+25)
        status="SAT" if pool else "UNSAT"
        require(run.returncode==0 and json.loads(run.stdout)["status"]==status,"witness search incomplete")
        audit=subprocess.run([sys.executable,str(ROOT/"runtime/core/verify.py"),str(src),str(cert),
            "10" if pool else "20","--seconds","15"],text=True,capture_output=True,timeout=25)
        require(audit.returncode==0 and json.loads(audit.stdout)["status"]==status and
                src.read_text()==lg.encode(len(rows),pool),"witness replay failed")
        witness=None
        if pool:
            selected=[int(v) for v in cert.read_text().split()[1:] if int(v)>0]
            require(len(selected)==1 and selected[0] in pool,"wrong witness selection")
            witness=rows[selected[0]-1]["name"]
        results.append(dict(kappa=str(kappa),native=status,
             verdict="REFUTED_POINTWISE_FOR_T3_WITNESS" if pool else "NO_VIOLATION_IN_FINITE_CATALOG",
             witness=witness,violations=len(pool),catalog_sha256=sha(path),cnf_sha256=sha(src),
             certificate_sha256=sha(cert)))
    require(any(r["kappa"]==str(KAPPA) and r["native"]=="SAT" for r in results),
            "expected strict pointwise feedback counterexample missing")
    g.dump(out/"summary.json",dict(catalog=len(rows),results=results))
    return dict(catalog=len(rows),queries=results,
                max_observed_kappa_required=str(max(Q(r["kappa_required"]) for r in rows)),
                scope="exact initial witnesses only, distinct data; no trajectory or R3 transfer")

def run(out,facts,temporal_graph,seconds):
    out.mkdir(parents=True,exist_ok=False)
    source=replay_temporal(temporal_graph,facts)
    # Independent witness branch runs even if the feedback graph has an
    # incomplete implication. Neither result can self-promote.
    results=energy_graph(out/"energy",facts,source,seconds)
    witnesses=witness_catalog(out/"witnesses",facts,seconds)
    summary=dict(route=facts["route"],endpoint=facts["endpoint"],scope=facts["scope"],
                 feedback=results,witnesses=witnesses,registered_nhc_certificate=False,
                 universal_regularity="UNKNOWN")
    g.dump(out/"summary.json",summary)
    print("NS_ORCH14_SUMMARY",json.dumps(summary),flush=True)
    if results["failures"] or results["blocked"] or len(results["relations"])!=7 or results["foreign_imports_rejected"]!=3:
        raise RuntimeError("feedback graph regression incomplete; do not promote")
