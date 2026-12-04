#!/usr/bin/env python3
"""ADAPTIVE49: non-resetting adaptive compact Taylor/pressure error ledger.

Every accepted step uses an exact reference, a uniform candidate residual
upper bound and conditional STABILITY45 comparison. Reanchoring error is
explicitly added. No step is inferred from sampled convergence.
"""
import argparse, gc, json, math
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
import ns_clock_certificate43 as cert
import ns_residual44 as res
import ns_stability45 as stab
import ns_handoff46 as hand
import ns_nonlinear_taylor47 as tay
import ns_spatial48 as spatial

L=Q(16); R=12; KS=(1,2,4)
SCOPE="ADAPTIVE49_CONDITIONAL_NONRESETTING_COMPACT_TAYLOR_LEDGER"
LIMIT=Q(64)
def req(ok,msg):
    if not ok: raise ValueError(msg)
def dump(p,d):
    p.write_text(json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+"\n")
def scale(a,k):return cert.scale_exact(a,int(k))
def prefix_controls(cs,s):
    """Left de Casteljau subdivision of scalar control upper bounds."""
    req(0<s<=1 and len(cs)>=1,"prefix domain")
    a=list(map(Q,cs));left=[a[0]]
    while len(a)>1:
        a=[(1-s)*x+s*y for x,y in zip(a,a[1:])]
        left.append(a[0])
    return left
def restricted_bound(cs,s):return max(prefix_controls(cs,s))
def compact_one(pair,p,base_den=cert.SCALE):
    ar,ai=pair
    ar,d=spatial.windowed(ar.astype(object),p)
    ai,e=spatial.windowed(ai.astype(object),p)
    req(d==e,"compact denominator")
    ur,ui=cert.curl(ar,ai,(ar.shape[-1]-1)//2)
    return (ur,ui),base_den*d
def initial_bounds(pair,p,source_receipt):
    ctrl,d=compact_one(pair,p)
    a=cert.norm_data(*ctrl,d,L)
    ip=hand.overlap(*ctrl,d);orig=cert.initial_bounds()
    e0=hand.ceilq(orig["u"]**2+L**3*a["s0"]-2*ip[0][0])
    e1=hand.ceilq(orig["w"]**2+L**3*(2*cert.PI_HI/L)**2*a["s1"]-2*ip[1][0])
    req(e0>=0 and e1>=0,"initial norm enclosure")
    old=[x for x in source_receipt["rows"] if x["domain"]=="R3_COMPACT" and x["r"]==R and x["p"]==p]
    req(len(old)==1,"SPATIAL48 matching reconstruction")
    # Match the independently computed displayed previous upper norms;
    # all actual propagation below uses new exact rational squared bounds.
    req(all(abs(float(cert.sqrt_up(v))-old[0]["initial_error_upper"][j])<=2e-9
            for j,v in enumerate((e0,e1))),"SPATIAL48 initial overlap replay")
    return e0,e1,a
def make_controls(pair,h):
    ar,ai=pair
    req(ar.dtype==ai.dtype==np.int64 and cert.symmetric(ar,ai),"dyadic start")
    A=(ar.astype(float)+1j*ai.astype(float))/cert.SCALE
    d1,d2,check=tay.taylor_derivatives(A)
    H=float(h)
    return [pair,spatial.quant(A+H*d1/2),spatial.quant(A+H*d1+H*H*d2/2)],check
def audit_macro(pair,h,p,grid,out):
    controls,check=make_controls(pair,h)
    np.savez_compressed(out/"potential_controls.npz",ar=np.stack([a for a,b in controls]),
        ai=np.stack([b for a,b in controls]),p=p,r=R,L=16,scale=cert.SCALE,
        interval=str(h),basis="BERNSTEIN_DEGREE_2_NOT_SNAPSHOTS")
    ctrl=[];d=None
    for v in controls:
        c,e=compact_one(v,p)
        if d is None:d=e
        req(d==e,"common denominator")
        ctrl.append(c)
    norms=[cert.norm_data(*c,d,L) for c in ctrl]
    fb=[stab.field_bounds(*c,d,L,grid) for c in ctrl]
    pack=tay.PackedProducts(ctrl)
    fits=[];old=res.compact_pressure
    def better(rr,ri,D,L0):
        i=len(fits)
        trials=[spatial.pressure_fit(rr,ri,D,L0,pr,pp,out/("pressure_%d_r%d_p%d.npz"%(i,pr,pp)))
                for pr,pp in ((16,6),(24,8))]
        fits.append(trials)
        return min(Q(x["fitted"]) for x in trials)
    res.compact_pressure=better
    try:a=tay.residual_audit(ctrl,d,norms,pack,[0,1,2],h,"adaptive_p%d"%p)
    finally:res.compact_pressure=old
    del pack,ctrl;gc.collect()
    result=dict(h=str(h),p=p,derivative_numeric_check=check,field_bounds=[{k:str(v) for k,v in x.items()} for x in fb],
                residual=a,pressure_fits=fits)
    dump(out/"audit.json",result)
    return controls,fb,a
def rates_for_prefix(fb,a,s):
    bounds={k:restricted_bound([x[k] for x in fb],s) for k in ("mu","G","H")}
    Rval=restricted_bound([Q(x["best"]) for x in a["controls"]],s)+Q(a["q_uncertainty"])
    req(Rval>0,"positive residual bound")
    return bounds,Rval
def step_trial(bounds,Rval,k,y,h,parts=16):
    # Limit growth to keep the chain away from the scalar comparison pole.
    # This is a search policy, NOT a mathematical requirement.
    if y>=LIMIT:return None
    cap=min(LIMIT,max(y+Q(1),2*y))
    choices=[]
    for eta,route,(A,B,C) in hand.rates(bounds,Rval,k):
        lo,_=hand.comparison(A,B,C,y,cap,parts)
        if lo>h:choices.append((lo,eta,route,A,B,C))
    if not choices:return None
    _,eta,route,A,B,C=max(choices,key=lambda v:v[0])
    left=y;right=cap
    for _ in range(14):
        mid=(left+right)/2
        if hand.comparison(A,B,C,y,mid,parts)[0]>h:right=mid
        else:left=mid
    Y=hand.ceilq(right);time=hand.comparison(A,B,C,y,Y,parts)[0]
    req(Y>=y and time>h,"outward endpoint comparison")
    return dict(y_start=str(y),y_before_reanchor=str(Y),time_lower=str(time),
                A=str(A),B=str(B),C=str(C),eta=str(eta),route=route,parts=parts)
def endpoint(controls,s,p):
    # Exact evaluation of the old polynomial at the accepted fraction s.
    # Round only the next *reference*, then account for its exact jump.
    # No rounding of the solution or deletion of previous error.
    a,b=s.numerator,s.denominator
    D=b*b;out=[];diff=[]
    for j in (0,1):
        v=scale(controls[0][j].astype(object),(b-a)**2)+scale(controls[1][j].astype(object),2*a*(b-a))+scale(controls[2][j].astype(object),a*a)
        rnd=np.frompyfunc(lambda x:round(Q(int(x),D)),1,1)(v)
        req(max(abs(int(x)) for x in rnd.flat)<2**60,"reanchor coefficient range")
        q=rnd.astype(np.int64)
        out.append(q);diff.append(v-scale(rnd,D))
    req(cert.symmetric(*out),"reanchor reality")
    if all(not np.any(x) for x in diff):return tuple(out),Q(0),Q(0)
    ctrl,d=compact_one(tuple(diff),p,cert.SCALE*D)
    n=cert.norm_data(*ctrl,d,L)
    return tuple(out),L**3*n["s0"],L**3*(2*cert.PI_HI/L)**2*n["s1"]
def add_jump(Y,k,j0,j1):
    req(min(Y,j0,j1)>=0,"jump input")
    if j0==j1==0:return Y
    return hand.ceilq((cert.sqrt_up(Y)+cert.sqrt_up(k*k*j0+j1))**2)
def replay(ledger,initial):
    live=dict(initial);t=Q(0)
    for row in ledger:
        req(Q(row["t0"])==t and Q(row["t1"])>t,"contiguous time")
        h=Q(row["t1"])-t
        req(h==Q(row["macro_h"])*Q(row["fraction"]),"accepted time fraction")
        bounds={k:Q(v) for k,v in row["bounds"].items()};rv=Q(row["R_exact"])
        j0,j1=Q(row["jump_L2_squared"]),Q(row["jump_curl_squared"])
        nxt={}
        for sk,z in row["chains"].items():
            k=int(sk);req(k in live and Q(z["y_start"])==live[k],"error reset or revived chain")
            Y=Q(z["y_before_reanchor"]);A,B,C=map(Q,(z["A"],z["B"],z["C"]))
            req((A,B,C)==stab.rates(bounds["mu"],bounds["G"],bounds["H"],rv,k,Q(z["eta"]),z["route"]),"rate replay")
            lo=hand.comparison(A,B,C,live[k],Y,int(z["parts"]))[0]
            req(lo==Q(z["time_lower"]) and lo>h,"crossing-time replay")
            end=add_jump(Y,k,j0,j1)
            req(end==Q(z["y_after_reanchor"]) and end>=Y,"reanchor replay")
            nxt[k]=end
        req(bool(nxt),"empty accepted chain")
        live=nxt;t=Q(row["t1"])
    return t,live
def run(args):
    rec,old=spatial.archived(args.controls,args.receipt)
    src=json.loads(args.spatial_receipt.read_text())
    req(src["scope"]==spatial.SCOPE and src["artifact_sha256"]==cert.sha(args.controls) and
        src["receipt_sha256"]==cert.sha(args.receipt),"pinned SPATIAL48 receipt")
    req(Q(rec["h"])==Q(1,10000),"archived initial potential")
    pair=old[0];e0,e1,norms=initial_bounds(pair,args.p,src)
    initial={k:k*k*e0+e1 for k in KS}
    live=dict(initial);t=Q(0);hmax=Q(args.max_h);h=hmax
    goal=Q(args.target);ledger=[];attempts=[]
    print("NS_ADAPTIVE49_INITIAL",json.dumps(dict(p=args.p,L2_squared=str(e0),curl_squared=str(e1),
        y={str(k):str(v) for k,v in initial.items()},y_approx={str(k):float(v) for k,v in initial.items()})),flush=True)
    for i in range(args.budget):
        if t>=goal or not any(y<LIMIT for y in live.values()):break
        h=min(h,goal-t);req(h>0,"macro step")
        out=args.out/("macro_%02d"%i);out.mkdir()
        controls,fb,a=audit_macro(pair,h,args.p,args.grid,out)
        accepted=None
        for j in range(args.halvings+1):
            s=Q(1,2**j);step=h*s
            bounds,rv=rates_for_prefix(fb,a,s)
            trials={k:z for k,y in live.items() if (z:=step_trial(bounds,rv,k,y,step)) is not None}
            attempts.append(dict(t=str(t),h=str(step),macro_h=str(h),fraction=str(s),
                                 residual_upper=float(rv),accepted_weights=list(trials)))
            print("NS_ADAPTIVE49_TRIAL",json.dumps(attempts[-1]),flush=True)
            if trials:
                accepted=(s,step,bounds,rv,trials);break
        if accepted is None:break
        s,step,bounds,rv,trials=accepted
        pair,j0,j1=endpoint(controls,s,args.p)
        nxt={}
        for k,z in trials.items():
            Y=Q(z["y_before_reanchor"]);end=add_jump(Y,k,j0,j1)
            z["y_after_reanchor"]=str(end);nxt[k]=end
        # The next macro begins with these very same dyadic coefficients.
        np.savez_compressed(out/"accepted_endpoint.npz",ar=pair[0],ai=pair[1],
                            scale=cert.SCALE,p=args.p,L=16,r=R,t=str(t+step))
        row=dict(t0=str(t),t1=str(t+step),macro_h=str(h),fraction=str(s),
            bounds={k:str(v) for k,v in bounds.items()},R_exact=str(rv),
            jump_L2_squared=str(j0),jump_curl_squared=str(j1),
            chains={str(k):z for k,z in trials.items()},
            endpoint_sha256=cert.sha(out/"accepted_endpoint.npz"))
        ledger.append(row);t+=step;live=nxt
        check_t,check_live=replay(ledger,initial);req(check_t==t and check_live==live,"ledger replay")
        print("NS_ADAPTIVE49_ACCEPT",json.dumps(dict(t0=row["t0"],t1=row["t1"],R=float(rv),
              y={str(k):float(v) for k,v in live.items()},jump_L2=float(cert.sqrt_up(j0)),
              jump_curl=float(cert.sqrt_up(j1)),conditional=True)),flush=True)
        dump(args.out/"progress.json",dict(ledger=ledger,attempts=attempts))
        h=min(hmax,2*step)
    T,final=replay(ledger,initial)
    req(T==t and final==live,"final replay")
    result=dict(scope=SCOPE,p=args.p,initial_error_squared=[str(e0),str(e1)],
        initial_y={str(k):str(v) for k,v in initial.items()},accepted_steps=len(ledger),
        macros_audited=len({a["t"] for a in attempts}),last_conditional_time=str(t),
        last_conditional_time_approx=float(t),target=str(goal),target_covered=t>=goal,
        final_y={str(k):str(v) for k,v in live.items()},final_y_approx={str(k):float(v) for k,v in live.items()},
        ledger=ledger,attempts=attempts,conditional_on_independent_analytic_review=True,
        actual_R3_gate_entry="UNKNOWN",universal_regularity="UNKNOWN",registered_nhc_certificate=False)
    dump(args.out/"summary.json",result)
    print("NS_ADAPTIVE49_SUMMARY",json.dumps({k:v for k,v in result.items() if k not in ("ledger","attempts")}),flush=True)
def selftest():
    cert.verify_pi()
    req(prefix_controls([1,3,5],Q(1,2))==[1,2,3],"linear Bernstein prefix")
    req(prefix_controls([0,4,0],Q(1,2))==[0,2,2],"quadratic Bernstein prefix")
    req(restricted_bound([1,3,9],Q(1))==9,"full Bernstein interval")
    # Exact comparison and nonzero error transfer fixture, not a PDE claim.
    b=dict(mu=Q(1),G=Q(1),H=Q(1));y=Q(1,16);rv=Q(1,10);h=Q(1,1000)
    z=step_trial(b,rv,2,y,h);req(z is not None,"finite comparison fixture")
    Y=Q(z["y_before_reanchor"]);j0=Q(1,10000);j1=Q(1,40000)
    end=add_jump(Y,2,j0,j1)
    req(end>Y>=y and add_jump(Y,2,Q(0),Q(0))==Y,"nonzero jump fixture")
    z["y_after_reanchor"]=str(end)
    row=dict(t0="0",t1=str(h),macro_h=str(2*h),fraction="1/2",bounds={k:str(v) for k,v in b.items()},
             R_exact=str(rv),jump_L2_squared=str(j0),jump_curl_squared=str(j1),chains={"2":z})
    req(replay([row],{2:y})==(h,{2:end}),"ledger fixture")
    bad=json.loads(json.dumps(row));bad["chains"]["2"]["y_start"]="0"
    try:replay([bad],{2:y})
    except ValueError:pass
    else:raise ValueError("reset accepted")
    bad=json.loads(json.dumps(row));bad["chains"]["2"]["y_after_reanchor"]=str(Y)
    try:replay([bad],{2:y})
    except ValueError:pass
    else:raise ValueError("discarded jump accepted")
    # Fractional endpoint fixture with real Fourier potential and a
    # nonzero rounding discrepancy; compare its exact numerator.
    ar=np.zeros((3,3,3,3),dtype=np.int64);ai=ar.copy()
    ar[1,0,1,1]=ar[1,2,1,1]=1
    zero=np.zeros_like(ar)
    P,j0,j1=endpoint([(zero,zero),(zero,zero),(ar,ai)],Q(1,2),4)
    req(not np.any(P[0]) and j0>0 and j1>0,"fractional reanchor fixture")
    P,j0,j1=endpoint([(zero,zero),(zero,zero),(ar,ai)],Q(1),4)
    req(np.array_equal(P[0],ar) and j0==j1==0,"exact endpoint fixture")
    print("NS_ADAPTIVE49_SELFTEST",json.dumps(dict(status="PASS",prefix=True,nonzero_jump=True,reset_rejected=True,discarded_jump_rejected=True,fractional_endpoint=True)),flush=True)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--controls",type=Path,required=True);p.add_argument("--receipt",type=Path,required=True)
    p.add_argument("--spatial-receipt",type=Path,required=True)
    p.add_argument("--p",type=int,choices=(4,6),default=6);p.add_argument("--grid",type=int,default=32)
    p.add_argument("--target",default="1/10");p.add_argument("--max-h",default="1/100")
    p.add_argument("--budget",type=int,default=6);p.add_argument("--halvings",type=int,default=7)
    a=p.parse_args()
    req(res.FAST and 1<=a.budget<=12 and 0<=a.halvings<=10 and Q(0)<Q(a.max_h)<=Q(a.target)<=Q(1,10),"campaign limits")
    selftest();a.out.mkdir(parents=True,exist_ok=False);run(a)
if __name__=="__main__":main()
