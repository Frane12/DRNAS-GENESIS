"""IRS-18: residual-driven spectral enrichment of the global rational reference.

All-time exact Bernstein envelope and barrier replay are unchanged. The
finite optimizer and mode ranking are candidate generation only.
"""
from fractions import Fraction as F
from . import ns62 as h, ns64 as mm, ns61 as t61, ns60, ns_fourier as ns

VERSION="ns65-adaptive-spectrum-v1"
POLICIES=((6,18,8),(6,24,8),(6,30,8),(4,12,8),(1,0,0))

def recipe(w,d,limit,c,coeff,check=lambda:None):
    return h.optimized_recipe(w,d,limit,c,coeff,check,policies=POLICIES)

def rank_missing(R,D,coeff,check=lambda:None):
    """Rank omitted conjugate pairs by exact maximum weighted contribution.

    The metric is the largest per-pair squared H1 norm among the elevated
    Bernstein coefficient ratios, not a claim about the unknown solution.
    Every mode still contributes to the global residual norm.
    """
    support={tuple(row["k"]) for row in coeff}
    states=mm.vector_bernstein(R,mm.ELEVATION,check)
    den=h.bernstein(h.poly_mul(D,D),len(states)-1)
    if min(den)<=0:raise ArithmeticError("nonpositive ranking denominator")
    scores={};peak=F(-1);peak_missing=F(0);peak_index=0
    for i,(state,b) in enumerate(zip(states,den)):
        check()
        pair={}
        for (k,p),v in state.items():
            if k<=ns.ZERO:continue
            pair[k]=pair.get(k,F(0))+2*ns.dot(k,k)*ns.dot(v,v)/(b*b)
        total=sum(pair.values(),F(0))
        missing=sum((s for k,s in pair.items() if k not in support),F(0))
        if total>peak:peak,peak_missing,peak_index=total,missing,i
        for k,s in pair.items():
            if k not in support and max(map(abs,k))<=16 and s>0:
                if k not in scores or s>scores[k][0]:scores[k]=(s,i)
    ordered=sorted(scores,key=lambda k:(-scores[k][0],k))
    return ordered,{"residual_degree":len(states)-1,
                    "eligible_missing_modes":len(ordered),
                    "peak_bernstein_index":peak_index,
                    "peak_missing_squared_fraction":str(peak_missing/peak if peak>0 else F(0)),
                    "dominant_missing":[{"k":list(k),"score_squared":str(scores[k][0]),
                                         "score_upper":str(ns60.sqrt_upper(scores[k][0])),
                                         "peak_index":scores[k][1]} for k in ordered[:12]]}

def pad(coeff,added,d):
    """Embed the existing reference into the larger family exactly."""
    out={tuple(row["k"]):{"k":list(row["k"]),"values":[list(v) for v in row["values"]]}
         for row in coeff}
    for k in added:
        if k in out or k<=ns.ZERO or max(map(abs,k))>16:raise ValueError("invalid added mode")
        out[k]={"k":list(k),"values":[[0,0] for _ in range(d)]}
    return [out[k] for k in sorted(out)]

def record_candidate(w,d,limit,c,coeff,check):
    P,D,R=recipe(w,d,limit,c,coeff,check)
    f=mm.exact_residual_envelope(R,check)
    bound,actual=mm.residual_bounds(f,D)
    return {"degree":d,"limit":limit,"c":c,"coeff":coeff,"P":P,"D":D,"R":R,"f":f,
            "bound":bound,"actual":actual}

def metrics(candidate):
    return {"degree":candidate["degree"],"mode_limit":candidate["limit"],
            "denominator_scale":candidate["c"],"positive_modes":len(candidate["coeff"]),
            "free_coordinates":2*candidate["degree"]*len(candidate["coeff"]),
            "exact_F_over_z2_upper":str(candidate["bound"]),
            "exact_F_upper":str(candidate["actual"]),
            "initial_F_upper":str(candidate["f"][-1]),
            "reference_terms":len(candidate["P"]),"full_residual_terms":len(candidate["R"])}

def refine(w,candidate,check):
    d,limit,c=candidate["degree"],candidate["limit"],candidate["c"]
    coeff,diagnostics=mm.refine(w,d,limit,c,candidate["coeff"],check)
    refined=record_candidate(w,d,limit,c,coeff,check)
    diagnostics.update({"refinement_warm_bound":str(candidate["bound"]),
                        "refinement_candidate_bound":str(refined["bound"]),
                        "refinement_improved":refined["bound"]<candidate["bound"]})
    # The exact bound decides; floating optimization may fail to improve.
    return min((candidate,refined),key=lambda a:(a["bound"],a["actual"])),diagnostics

def try_barrier(task,candidate,attempts,check):
    P,D,R,f=candidate["P"],candidate["D"],candidate["R"],candidate["f"]
    for mode in ("strain","signed"):
        check()
        g,legacy=h.compact_envelopes(P,R,mode,check)
        for elev,env in ((mm.ELEVATION,f),(0,legacy)):
            proof,report=h.optimized_barrier_search(g,env,D,check)
            attempts.append(dict(metrics(candidate),**report,event="barrier_test",
                                 envelope=mode,residual_degree=elev,
                                 status="PASS" if proof is not None else "NO_GLOBAL_BARRIER"))
            if proof is not None:
                return {"method":VERSION,"task_sha256":t61.digest(task),"degree":candidate["degree"],
                        "mode_limit":candidate["limit"],"denominator_scale":candidate["c"],
                        "coefficients":candidate["coeff"],"envelope":mode,"residual_degree":elev,
                        "proof":proof}
    return None

def search(task,w,check):
    attempts=[]
    try:
        for d,limit,c in ((6,18,8),(4,12,8),(1,0,0)):
            check()
            try:
                coeff,wm=h.optimized_candidate(w,d,limit,c,check)
                if coeff is None:
                    attempts.append(dict(wm,event="initial_candidate_unavailable",degree=d,mode_limit=limit))
                    continue
                best=record_candidate(w,d,limit,c,coeff,check)
                attempts.append(dict(metrics(best),event="initial_candidate",optimizer=wm))
                if limit:
                    try:
                        best,diag=refine(w,best,check)
                        attempts.append(dict(metrics(best),event="baseline_refinement",optimizer=diag))
                    except (ArithmeticError,ValueError,ns.WorkLimit) as exc:
                        attempts.append(dict(metrics(best),event="baseline_refinement_rejected",reason=str(exc)))
                proof=try_barrier(task,best,attempts,check)
                if proof is not None:return proof,attempts
                if (d,limit,c)!=(6,18,8):continue
                for new_limit in (24,30):
                    check()
                    order,rank=rank_missing(best["R"],best["D"],best["coeff"],check)
                    added=order[:max(0,new_limit-len(best["coeff"]))]
                    if not added:
                        attempts.append(dict(metrics(best),event="no_missing_mode",ranking=rank))
                        break
                    prev=best
                    attempts.append(dict(metrics(prev),event="enrichment_selection",
                                         target_limit=new_limit,added_modes=[list(k) for k in added],ranking=rank))
                    try:
                        embedded=record_candidate(w,d,new_limit,c,pad(prev["coeff"],added,d),check)
                        if (embedded["P"]!=prev["P"] or embedded["R"]!=prev["R"] or
                            embedded["D"]!=prev["D"] or embedded["bound"]!=prev["bound"]):
                            raise ArithmeticError("zero-extension changed reference")
                        candidate,diag=refine(w,embedded,check)
                        improved=(candidate["bound"],candidate["actual"])<(prev["bound"],prev["actual"])
                        attempts.append(dict(metrics(candidate),event="enrichment_result",
                                             previous_bound=str(prev["bound"]),
                                             added_modes=[list(k) for k in added],accepted=improved,
                                             zero_extension_exact=True,optimizer=diag))
                        proof=try_barrier(task,candidate,attempts,check)
                        if proof is not None:return proof,attempts
                        if improved:best=candidate
                    except (ArithmeticError,ValueError,ns.WorkLimit) as exc:
                        attempts.append(dict(metrics(prev),event="enrichment_rejected",
                                             target_limit=new_limit,reason=str(exc)))
                attempts.append(dict(metrics(best),event="best_adaptive_candidate"))
            except ns.WorkLimit:
                attempts.append({"event":"candidate_work_limit","degree":d,"mode_limit":limit})
            except (ArithmeticError,ValueError) as exc:
                attempts.append({"event":"candidate_rejected","degree":d,"mode_limit":limit,"reason":str(exc)})
    except TimeoutError:
        attempts.append({"status":"DEADLINE"})
    return None,attempts

def verify(task,cert):
    """Regenerate all modes and all-time certificate; never run the search."""
    try:
        if set(cert)!={"method","task_sha256","degree","mode_limit","denominator_scale","coefficients",
                      "envelope","residual_degree","proof"}:return False
        if task.get("method")!="adaptive_minimax_bootstrap" or cert["method"]!=VERSION or cert["task_sha256"]!=t61.digest(task):return False
        _,order,w=ns.parse(task)
        if order!=3:return False
        P,D,R=recipe(w,cert["degree"],cert["mode_limit"],cert["denominator_scale"],cert["coefficients"])
        g,f=mm.envelopes(P,R,cert["envelope"],cert["residual_degree"])
        row=cert["proof"]
        if type(row) is not dict:return False
        expected=h.rational_certificate_row(g,f,D,ns.rational(row["q"]),row["shape_a"],row["shape_c"],
                                             row["shape_r"],row["split"],row["elevation"])
        return expected is not None and expected==row
    except (ValueError,TypeError,KeyError,ArithmeticError,IndexError,OverflowError,ns.WorkLimit):
        return False
