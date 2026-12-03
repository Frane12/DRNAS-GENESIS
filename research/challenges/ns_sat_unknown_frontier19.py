#!/usr/bin/env python3
"""ORCH19: attack the three ORCH18 UNKNOWN descriptors without changing data."""
import argparse
import itertools
import json
import sys
from fractions import Fraction as Q
from pathlib import Path
import ns_sat_adaptive_decomposition18 as old

g,lg,core=old.g,old.lg,old.core
require=old.require
PARENT_GRID=tuple(old.GRID)
GRID=PARENT_GRID+((Q(3,8),Q(1,2)),(Q(1,2),Q(1,4)),
    (Q(3,4),Q(1,8)),(Q(7,8),Q(1,16)),(Q(15,16),Q(1,32)))
WEIGHTS=(Q(0),Q(1,2),Q(1))
NAMES=("strong_broad_overlap","unresolved_remainder","strict_boundary_control")
SCOPE=old.SCOPE
ROOT=old.ROOT

def weighted(atoms,tau,weights):
    require(len(weights)==len(atoms) and all(0<=w<=1 for w in weights),
            "invalid reference fractions")
    kept=[i for i,w in enumerate(weights) if w>0]
    reduced=[dict(atoms[i],m=atoms[i]["m"]*weights[i]) for i in kept]
    omitted=sum(((1-w)*a["m"] for a,w in zip(atoms,weights)),Q(0))
    return reduced,tau+omitted,kept,omitted

def replay_reference(atoms,tau,weights,base_pairs,record):
    reduced,eps,kept,omitted=weighted(atoms,tau,weights)
    require(record["weights"]==list(map(str,weights)) and record["kept_indices"]==kept,
            "reference identity drift")
    require(Q(record["omitted_mass"])==omitted and Q(record["effective_tail"])==eps,
            "lost initial mass or remainder")
    require(record["scope"]==SCOPE,"foreign reference scope")
    pairs=record["pairs"]
    old.audit_matrix(reduced,pairs)
    n=len(atoms);k=len(kept)
    # The geometry is unchanged. Every retained ordered term must scale by
    # precisely theta_i theta_j. The omitted fractions stay in the error.
    for i,ii in enumerate(kept):
        for j,jj in enumerate(kept):
            p=base_pairs[ii*n+jj];r=pairs[i*k+j];scale=weights[ii]*weights[jj]
            require(Q(r["J"])==scale*Q(p["J"]) and Q(r["F"])==scale*Q(p["F"])
                    and Q(r["factor"])==Q(p["factor"]) and Q(r["rate"])==Q(p["rate"]),
                    "fractional pair accounting")
    return reduced,eps,omitted

def tail_ceiling(row,omitted):
    # Strictly less than this is required for the ORIGINAL remainder tau.
    if "B" not in row:
        return None
    return Q(row["b"])/Q(row["B"])-Q(row["W"])-omitted

def audit_row(row,idx,refs,states):
    r,p=idx
    require(row["ref_index"]==r and row["reference_weights"]==refs[r]["weights"],
            "foreign reference index")
    reduced,eps,omitted=states[r]
    valid=old.audit_candidate(reduced,eps,refs[r]["pairs"],row,2**len(reduced)-1,p)
    ceiling=tail_ceiling(row,omitted)
    require(row["strict_original_tail_ceiling"]==(None if ceiling is None else str(ceiling)),
            "remainder threshold drift")
    if ceiling is not None:
        require(valid is ((eps-omitted)<ceiling),"strict remainder equivalence")
    return valid

def obstruction(t,atoms,tau,base_pairs):
    # Analytic restrictions on THIS envelope/heat-reference method, not
    # on Navier-Stokes or on actual signed Fourier interaction.
    if t["case"]=="strong_broad_overlap":
        n=len(atoms)
        require(n==3 and tau==0 and all(a["m"]==4 for a in atoms),
                "foreign broad obstruction data")
        for i,a in enumerate(atoms):
            p=base_pairs[i*n+i]
            # For ANY split radius r: either 2rH/L>=1, or D/r>1.
            require(Q(p["output_lower"])==0 and Q(p["factor"])==1
                    and 2*a["H"]*Q(p["dot_upper"])>=a["L"],"self bound premise")
        return dict(kind="ALL_FRACTIONS_CURRENT_ENVELOPE_BLOCKED",
            premise="epsilon<b<1 forces every retained mass >3; all self envelope factors =1",
            deduction="W >= (2/3) F >= sum_i (retained_mass_i)^2/3 >9; B>=1; no strict admission",
            scope="continuous fractions and all positive a,b with a+b<1; ORCH18 envelope only")
    if t["case"]=="unresolved_remainder":
        require(len(atoms)==1 and atoms[0]["m"]==4 and tau==Q(1,2),
                "foreign unresolved obstruction data")
        require(Q(base_pairs[0]["J"])==8,"self heat coefficient")
        return dict(kind="ALL_FRACTIONS_CURRENT_ENVELOPE_BLOCKED",
            premise="epsilon<b<1 implies retained mass >7/2 and J>49/8; a<1",
            deduction="B>=exp(J/a)>2, epsilon>=1/2, so B(epsilon+W)>1",
            scope="continuous fractions and all positive a,b with a+b<1; ORCH18 envelope only")
    require(t["case"]=="strict_boundary_control" and not atoms and tau==Q(1,4),
            "foreign boundary datum")
    return dict(kind="GRID_LIMIT_NOT_PDE_LIMIT",
        premise="zero heat reference, X0<=1/4<1",
        deduction="X'+(1-X)Y<=0 implies X<=1/4 and integral Y<=1/3 on all smooth intervals",
        scope="standard small-data Xminus1 argument conditional on analytic PDE premises")

def run_case(out,t,seconds):
    out.mkdir()
    # Re-execute unchanged parent algorithm and native finite decisions.
    old.GRID=PARENT_GRID
    parent=old.run_case(out/"parent18",t,seconds)
    require(parent["status"]=="UNKNOWN_CATALOG","parent unknown regression")
    g.dump(out/"target.json",t);t=lg.read(out/"target.json")
    atoms,tau=old.parse(t)
    base_pairs=old.matrix(atoms)
    g.dump(out/"parent_pairs.json",base_pairs)
    base_pairs=lg.read(out/"parent_pairs.json")
    old.audit_matrix(atoms,base_pairs)

    old.GRID=GRID
    try:
        fractions=list(itertools.product(WEIGHTS,repeat=len(atoms)))
        refs=[]
        for theta in fractions:
            reduced,eps,kept,omitted=weighted(atoms,tau,theta)
            refs.append(dict(scope=SCOPE,weights=list(map(str,theta)),kept_indices=kept,
                omitted_mass=str(omitted),effective_tail=str(eps),pairs=old.matrix(reduced)))
        g.dump(out/"references.json",refs);refs=lg.read(out/"references.json")
        require(len(refs)==len(fractions),"missing reference")
        states=[replay_reference(atoms,tau,theta,base_pairs,ref)
                for theta,ref in zip(fractions,refs)]
        indices=list(itertools.product(range(len(refs)),range(len(GRID))))
        rows=[]
        for r,p in indices:
            reduced,eps,omitted=states[r]
            row=old.candidate(reduced,eps,refs[r]["pairs"],2**len(reduced)-1,p)
            ceiling=tail_ceiling(row,omitted)
            rows.append(dict(row,ref_index=r,reference_weights=refs[r]["weights"],
                strict_original_tail_ceiling=None if ceiling is None else str(ceiling)))
        g.dump(out/"candidates.json",rows);rows=lg.read(out/"candidates.json")
        require(len(rows)==len(indices),"missing catalog rows")
        valid={i+1 for i,(row,idx) in enumerate(zip(rows,indices))
               if audit_row(row,idx,refs,states)}
        old_subset={i+1 for i,(r,p) in enumerate(indices)
                    if p<len(PARENT_GRID) and all(w in (0,1) for w in fractions[r])}
        require(not valid.intersection(old_subset),"unchanged parent subset drift")
        decisions=[]
        old.native(out,"parent_grid_and_binary",rows,valid.intersection(old_subset),decisions)
        any_index=old.native(out,"any_fractional_or_expanded",rows,valid,decisions)
        fractional={i for i in valid if Q(1,2) in fractions[indices[i-1][0]]}
        old.native(out,"fractional_admission",rows,fractional,decisions)
        selected=None;graph_result=None;chosen=None
        if any_index is not None:
            score=lambda i:(-Q(rows[i-1]["full_clock"]),Q(rows[i-1]["margin"]),-i)
            best=max(valid,key=score)
            chosen=old.native(out,"best_clock",rows,{best},decisions)
            require(chosen==best,"native best mismatch")
            old.native(out,"strictly_better",rows,{i for i in valid if score(i)>score(best)},decisions)
            selected=rows[best-1]
        thresholds={i+1:Q(row["strict_original_tail_ceiling"]) for i,row in enumerate(rows)
                    if row["strict_original_tail_ceiling"] is not None}
        require(bool(thresholds),"no evaluable threshold")
        maximum=max(thresholds.values())
        threshold_index=min(i for i,v in thresholds.items() if v==maximum)
        require(old.native(out,"max_tail_threshold",rows,{threshold_index},decisions)==threshold_index,
                "native threshold mismatch")
        old.native(out,"larger_tail_threshold",rows,{i for i,v in thresholds.items() if v>maximum},decisions)
        # Native choices for thresholds are catalog optimizations, NOT
        # admission certificates when the actual tail exceeds the threshold.
        tamper=0
        ref=refs[-1];theta=fractions[-1]
        for bad in (dict(ref,effective_tail=str(Q(ref["effective_tail"])+1)),dict(ref,scope="T3")):
            try:replay_reference(atoms,tau,theta,base_pairs,bad)
            except ValueError:tamper+=1
            else:raise ValueError("foreign reference accepted")
        if ref["pairs"]:
            try:replay_reference(atoms,tau,theta,base_pairs,dict(ref,pairs=ref["pairs"][:-1]))
            except ValueError:tamper+=1
            else:raise ValueError("missing interaction accepted")
        idx=indices[threshold_index-1];row=rows[threshold_index-1]
        for bad in (dict(row,strict_original_tail_ceiling="999"),dict(row,epsilon=str(Q(row["epsilon"])+1))):
            try:audit_row(bad,idx,refs,states)
            except ValueError:tamper+=1
            else:raise ValueError("tampered threshold or remainder accepted")
        g.dump(out/"decisions.json",decisions)
        source=dict(parent_summary_sha256=lg.sha(out/"parent18"/"summary.json"),
            target_sha256=lg.sha(out/"target.json"),pair_matrix_sha256=lg.sha(out/"parent_pairs.json"),
            fractional_references_sha256=lg.sha(out/"references.json"),
            candidates_sha256=lg.sha(out/"candidates.json"),decisions_sha256=lg.sha(out/"decisions.json"),
            selected_index=chosen,source_revision=lg.git_head(ROOT),
            parent_worker_sha256=lg.sha(Path(old.__file__)),
            consumer_sha256=lg.sha(Path(__file__)),
            premise="same initial descriptor, heat reference uses exact atom fractions, every omitted fraction charged")
        if selected is not None:
            graph_result=old.graph(out/"graph",t,selected,source,seconds)
            require(graph_result["entailed"]==5 and graph_result["unknown"]==2
                    and graph_result["foreign_imports_rejected"]==4
                    and not graph_result["failures"] and not graph_result["blocked"],
                    "scoped graph regression")
        diag=obstruction(t,atoms,tau,base_pairs)
        result=dict(case=t["case"],scope=SCOPE,parent_status=parent["status"],
            reference_choices=len(refs),candidates=len(rows),admitted=len(valid),
            fractional_admitted=len(fractional),actual_tail=str(tau),
            best_strict_tail_ceiling=str(maximum),threshold_weights=rows[threshold_index-1]["reference_weights"],
            threshold_param=rows[threshold_index-1]["param"],selected_weights=None if selected is None else selected["reference_weights"],
            selected_b=None if selected is None else selected["b"],selected_a=None if selected is None else selected["a"],
            clock=None if selected is None else selected["full_clock"],diagnostic=diag,
            tamper_controls=tamper,native_sat=sum(d["status"]=="SAT" for d in decisions),
            native_unsat=sum(d["status"]=="UNSAT" for d in decisions),source=source,graph=graph_result,
            status="ADMITTED_CONDITIONAL" if selected is not None else "UNKNOWN_CATALOG",
            registered_nhc_certificate=False,universal_regularity="UNKNOWN")
        g.dump(out/"summary.json",result)
        print("NS_ORCH19_CASE",json.dumps(result),flush=True)
        return result
    finally:
        old.GRID=PARENT_GRID

def main():
    if hasattr(sys,"set_int_max_str_digits"):sys.set_int_max_str_digits(100000)
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--seconds",type=float,default=10)
    a=p.parse_args()
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    targets={t["case"]:t for t in old.tests()}
    require(all(name in targets for name in NAMES),"missing parent frontier")
    results=[];failures=[]
    for i,name in enumerate(NAMES):
        try:results.append(run_case(out/("case_%02d"%i),targets[name],a.seconds))
        except (ValueError,RuntimeError,AssertionError,KeyError,ArithmeticError,OSError) as exc:
            failures.append(dict(case=name,reason=type(exc).__name__+": "+str(exc)))
    by={r["case"]:r for r in results}
    for name in NAMES:
        expected="ADMITTED_CONDITIONAL" if name=="strict_boundary_control" else "UNKNOWN_CATALOG"
        if by.get(name,{}).get("status")!=expected:
            failures.append(dict(case=name,reason="expected scoped regression did not hold"))
    summary=dict(scope=SCOPE,cases=len(NAMES),completed=len(results),
        candidates=sum(r["candidates"] for r in results),
        admitted_candidates=sum(r["admitted"] for r in results),
        recovered_cases=sum(r["status"]=="ADMITTED_CONDITIONAL" for r in results),
        unknown_cases=sum(r["status"]=="UNKNOWN_CATALOG" for r in results),
        native_sat=sum(r["native_sat"] for r in results),native_unsat=sum(r["native_unsat"] for r in results),
        graph_entailments=sum(r["graph"]["entailed"] for r in results if r["graph"]),
        graph_unknown=sum(r["graph"]["unknown"] for r in results if r["graph"]),
        failures=failures,registered_nhc_certificate=False,universal_regularity="UNKNOWN",
        open_obligation="Find a sharper analytic method for strong broad interactions or independently certify a new remainder decomposition; arbitrary data not covered")
    g.dump(out/"summary.json",dict(summary,results=results))
    print("NS_ORCH19_SUMMARY",json.dumps(summary),flush=True)
    if failures:raise RuntimeError("ORCH19 frontier regression failed")

if __name__=="__main__":main()
