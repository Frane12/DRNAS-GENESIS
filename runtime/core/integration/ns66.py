"""IRS-19: global temporal degree enrichment and initial PDE-jet anchor.

Only the generator uses optimization. The entire rational reference,
full defect, strict cap and global Bernstein margin are replayed exactly.
"""
from fractions import Fraction as F
from math import comb
from . import ns62 as h, ns64 as mm, ns65 as sp, ns61 as t61, ns60, ns_fourier as ns

VERSION="ns66-temporal-enrichment-v1"
POLICIES=tuple((d,n,8) for d in (6,8,10,12) for n in (18,24,30))+((4,12,8),(1,0,0))

def recipe(w,d,limit,c,coeff,check=lambda:None):
    return h.optimized_recipe(w,d,limit,c,coeff,check,policies=POLICIES)

def elevate(coeff,d,new_d):
    """Exact Bernstein degree elevation followed by explicit grid rounding.

    C0=0. Return the exact maximum coordinate rounding error in physical
    coefficient units. This is not claimed to be an exact embedding.
    """
    if type(d) is not int or type(new_d) is not int or not 1<=d<new_d<=12:
        raise ValueError("temporal degree")
    result=[];worst=F(0)
    for row in coeff:
        old=[[0,0]]+row["values"];values=[]
        if len(old)!=d+1:raise ValueError("old degree")
        for j in range(1,new_d+1):
            v=[]
            for k in range(2):
                a=sum((F(comb(d,i)*comb(new_d-d,j-i),comb(new_d,j))*old[i][k]
                       for i in range(max(0,j-new_d+d),min(d,j)+1)),F(0))
                b=round(a)
                worst=max(worst,abs(a-b)/h.OPTIMIZED_GRID)
                v.append(b)
            values.append(v)
        result.append({"k":list(row["k"]),"values":values})
    return result,worst

def initial_jet(w,d,c,coeff,check=lambda:None):
    """Set each free first control coefficient to the exact PDE-jet target.

    R/z² at z=1 equals B(u0,u0)-d(1+c)C1/2. The heat reference
    contributes zero linear defect there. Round the free coordinates,
    reconstruct the transverse pivot exactly, and retain all omitted modes.
    """
    state=ns.initial(w)
    nl=ns.initial(ns60.nonlinear(h.renewal_lift(state),h.renewal_lift(state),check))
    out=[]
    for row in coeff:
        k=tuple(row["k"]);v=nl.get((k,1),ns.ZERO)
        pivot=max(range(3),key=lambda i:abs(k[i]))
        pair=[round(F(2*h.OPTIMIZED_GRID,d*(1+c))*v[i]) for i in range(3) if i!=pivot]
        values=[list(a) for a in row["values"]]
        values[0]=pair
        out.append({"k":list(k),"values":values})
    return out

def record(w,d,limit,c,coeff,check):
    P,D,R=recipe(w,d,limit,c,coeff,check)
    f=mm.exact_residual_envelope(R,check)
    bound,actual=mm.residual_bounds(f,D)
    return {"degree":d,"limit":limit,"c":c,"coeff":coeff,"P":P,"D":D,"R":R,"f":f,
            "bound":bound,"actual":actual}

def optimize(w,candidate,check,locked=False,baseline=False):
    d,limit,c=candidate["degree"],candidate["limit"],candidate["c"]
    coeff,diag=mm.refine(w,d,limit,c,candidate["coeff"],check,max_degree=14,
                         betas=(16,64,256) if baseline else (16,64,256),
                         iterations=100 if baseline else 100,lock_first=locked)
    result=record(w,d,limit,c,coeff,check)
    diag.update({"warm_exact_bound":str(candidate["bound"]),
                 "refined_exact_bound":str(result["bound"]),"initial_jet_locked":locked})
    return min((candidate,result),key=lambda a:(a["bound"],a["actual"])),diag

def barrier(task,a,attempts,check):
    for mode in ("strain","signed"):
        g,_=h.compact_envelopes(a["P"],{},mode,check)
        row,report=h.optimized_barrier_search(g,a["f"],a["D"],check)
        attempts.append(dict(sp.metrics(a),**report,event="barrier_test",envelope=mode,
                             residual_degree=mm.ELEVATION,status="PASS" if row else "NO_GLOBAL_BARRIER"))
        if row is not None:
            return {"method":VERSION,"task_sha256":t61.digest(task),"degree":a["degree"],
                    "mode_limit":a["limit"],"denominator_scale":a["c"],
                    "coefficients":a["coeff"],"envelope":mode,"residual_degree":mm.ELEVATION,"proof":row}
    return None

def search(task,w,check):
    attempts=[]
    try:
        d,limit,c=6,18,8
        coeff,wm=h.optimized_candidate(w,d,limit,c,check)
        if coeff is not None:
            best=record(w,d,limit,c,coeff,check)
            best,diag=optimize(w,best,check,baseline=True)
            attempts.append(dict(sp.metrics(best),event="baseline_refinement",optimizer=diag))
            proof=barrier(task,best,attempts,check)
            if proof is not None:return proof,attempts
            # Reconstruct the exact IRS-18 support adaptively, then freeze it.
            for limit in (24,30):
                order,ranking=sp.rank_missing(best["R"],best["D"],best["coeff"],check)
                added=order[:max(0,limit-len(best["coeff"]))]
                if not added:break
                warm=record(w,d,limit,c,sp.pad(best["coeff"],added,d),check)
                if warm["P"]!=best["P"] or warm["R"]!=best["R"] or warm["bound"]!=best["bound"]:
                    raise ArithmeticError("spectral embedding mismatch")
                a,diag=optimize(w,warm,check,baseline=True)
                if (a["bound"],a["actual"])<(best["bound"],best["actual"]):best=a
                attempts.append(dict(sp.metrics(a),event="baseline_spectral_enrichment",
                                     added_modes=[list(k) for k in added],optimizer=diag))
                proof=barrier(task,a,attempts,check)
                if proof is not None:return proof,attempts
            attempts.append(dict(sp.metrics(best),event="frozen_spectrum_baseline"))
            for new_d in (8,10,12):
                check()
                try:
                    coeff,rounding=elevate(best["coeff"],best["degree"],new_d)
                    warm=record(w,new_d,best["limit"],c,coeff,check)
                    attempts.append(dict(sp.metrics(warm),event="temporal_elevation",
                                         previous_degree=best["degree"],previous_bound=str(best["bound"]),
                                         coordinate_rounding_upper=str(rounding)))
                    a,diag=optimize(w,warm,check)
                    attempts.append(dict(sp.metrics(a),event="temporal_refinement",optimizer=diag))
                    # Exact initial jet is a second candidate, with first controls
                    # held fixed during numerical optimization. Keep unrestricted.
                    anchored=record(w,new_d,best["limit"],c,initial_jet(w,new_d,c,a["coeff"],check),check)
                    attempts.append(dict(sp.metrics(anchored),event="initial_jet_anchor"))
                    b,diag2=optimize(w,anchored,check,locked=True)
                    attempts.append(dict(sp.metrics(b),event="anchored_refinement",optimizer=diag2))
                    for candidate in sorted((a,b),key=lambda v:(v["bound"],v["actual"])):
                        if (candidate["bound"],candidate["actual"])<(best["bound"],best["actual"]):best=candidate
                        proof=barrier(task,candidate,attempts,check)
                        if proof is not None:return proof,attempts
                    attempts.append(dict(sp.metrics(best),event="best_temporal_candidate",tested_degree=new_d))
                except ns.WorkLimit as exc:
                    attempts.append({"event":"temporal_work_limit","degree":new_d,"reason":str(exc)})
                except (ArithmeticError,ValueError) as exc:
                    attempts.append({"event":"temporal_candidate_rejected","degree":new_d,"reason":str(exc)})
        else:
            attempts.append(dict(wm,event="odd_candidate_unavailable"))
        # Keep previous heat control as an independent sufficient option.
        heat=record(w,1,0,0,[],check)
        proof=barrier(task,heat,attempts,check)
        if proof is not None:return proof,attempts
    except TimeoutError:
        attempts.append({"status":"DEADLINE"})
    except ns.WorkLimit as exc:
        attempts.append({"status":"FOURIER_WORK_LIMIT","reason":str(exc)})
    except (ArithmeticError,ValueError) as exc:
        attempts.append({"status":"CANDIDATE_REJECTED","reason":str(exc)})
    return None,attempts

def verify(task,cert):
    try:
        if set(cert)!={"method","task_sha256","degree","mode_limit","denominator_scale","coefficients",
                      "envelope","residual_degree","proof"}:return False
        if task.get("method")!="temporal_minimax_bootstrap" or cert["method"]!=VERSION or cert["task_sha256"]!=t61.digest(task):return False
        if type(cert["residual_degree"]) is not int or cert["residual_degree"]!=mm.ELEVATION:return False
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
