#!/usr/bin/env python3
"""ADAPTIVE50: retain residual cross term and optimize dissipation split.

Conditional a posteriori experiment. Analytic inputs are STABILITY45's
signed energy estimates; no universal or actual gate-entry claim.
"""
import argparse, json, math, sys
from pathlib import Path
from fractions import Fraction as Q
import ns_adaptive49 as old
import ns_stability45 as stab
import ns_handoff46 as hand
import ns_clock_certificate43 as cert

SCOPE="ADAPTIVE50_CONDITIONAL_DIRECT_RESIDUAL_LEDGER"
NU=stab.NU
DELTAS=tuple(map(Q,("1/8","1/4","3/8","1/2","5/8","3/4")))
OLD_REPLAY=old.replay
OLD_SELFTEST=old.selftest
req=old.req

def sqrt_up(x):
    req(x>=0,"sqrt domain")
    d=2**40
    a=x.numerator*d*d
    b=x.denominator
    z=math.isqrt(a//b)
    if z*z*b<a:z+=1
    return Q(z,d)

def upper_rate(b,R,k,y):
    # y=k^2 X0^2+X1^2. The residual L2 pairing is <=2 k R sqrt(y).
    # In y'/2 allocate delta*nu to z*X2, and (1-delta)*nu
    # to c X1^(3/2) X2^(3/2), c=2/5.
    # After multiplying by two their respective maxima are
    # z^2/(2 delta nu) and 27*y^3/(5000*((1-delta)*nu)^3).
    # Route H: z=R, signed strain and Hessian terms retained.
    # Route G: integrate Hessian term by parts as in STABILITY45;
    # z=G sqrt(y)/k+R; omit nonpositive diffusion of X1.
    # Each exact real expression is nondecreasing in y>=0.
    mu,G,H=(b[x] for x in ("mu","G","H"))
    req(min(mu,G,H,y)>=0 and R>0 and k>=1 and NU>0,"rate domain")
    sy=sqrt_up(y)
    ah=2*max(mu,2*mu-k*k*NU)+H/k
    ag=2*mu
    common=2*k*R*sy
    zg=G*sy/k+R
    return common+min(
        min(ah*y+R*R/(2*d*NU),ag*y+zg*zg/(2*d*NU))
        +Q(27,5000)*y**3/((1-d)*NU)**3 for d in DELTAS)

def lower_time(b,R,k,y,Y,n):
    req(0<=y<Y and n>0,"crossing domain")
    # Right sum of reciprocals of upper rates. Since the minimum of
    # nondecreasing exact rate functions is nondecreasing, this is a
    # lower bound on the first-crossing time; every term rounds down.
    step=(Y-y)/n; den=2**80; total=0
    for i in range(1,n+1):
        q=step*den/upper_rate(b,R,k,y+i*step)
        total+=q.numerator//q.denominator
    return Q(total,den)

def step_trial(b,R,k,y,h,parts=32):
    if y>=old.LIMIT:return None
    cap=min(old.LIMIT,max(y+1,2*y))
    if lower_time(b,R,k,y,cap,parts)<=h:return None
    l,r=y,cap
    for _ in range(16):
        m=(l+r)/2
        if lower_time(b,R,k,y,m,parts)>h:r=m
        else:l=m
    Y=hand.ceilq(r);t=lower_time(b,R,k,y,Y,parts)
    req(Y>=y and t>h,"outward endpoint comparison")
    return dict(y_start=str(y),y_before_reanchor=str(Y),time_lower=str(t),
                scheme="DIRECT_RESIDUAL_MIN_SPLIT",parts=parts)

def replay(ledger,initial):
    live=dict(initial);t=Q(0)
    for row in ledger:
        req(Q(row["t0"])==t and Q(row["t1"])>t,"contiguous time")
        h=Q(row["t1"])-t
        req(h==Q(row["macro_h"])*Q(row["fraction"]),"accepted time fraction")
        b={k:Q(v) for k,v in row["bounds"].items()};R=Q(row["R_exact"])
        j0,j1=Q(row["jump_L2_squared"]),Q(row["jump_curl_squared"])
        nxt={}
        for sk,z in row["chains"].items():
            k=int(sk)
            req(k in live and Q(z["y_start"])==live[k],"error reset or revived chain")
            req(z["scheme"]=="DIRECT_RESIDUAL_MIN_SPLIT","scheme")
            Y=Q(z["y_before_reanchor"])
            lo=lower_time(b,R,k,live[k],Y,int(z["parts"]))
            req(lo==Q(z["time_lower"]) and lo>h,"crossing-time replay")
            end=old.add_jump(Y,k,j0,j1)
            req(end==Q(z["y_after_reanchor"]) and end>=Y,"reanchor replay")
            nxt[k]=end
        req(bool(nxt),"empty accepted chain")
        live=nxt;t=Q(row["t1"])
    return t,live

def selftest():
    # Verify new formula against old fixed delta=1/2, using exact-square
    # inputs and every legacy route / Young parameter. This is algebra
    # regression, not independent review of the PDE derivation.
    for b in (dict(mu=Q(1),G=Q(2),H=Q(3)),dict(mu=Q(9),G=Q(5),H=Q(2))):
        for k in (1,2,4):
            for y in (Q(0),Q(1,16),Q(1),Q(9,4),Q(4)):
                R=Q(3,5)
                for eta,route,(A,B,C) in hand.rates(b,R,k):
                    req(upper_rate(b,R,k,y)<=A*y+B+C*y**3,"old Young bound regression")
            req(lower_time(b,R,k,Q(1,16),Q(1,8),64)>=lower_time(b,R,k,Q(1,16),Q(1,8),32),"nested right sum")
    OLD_SELFTEST()
    print("NS_ADAPTIVE50_SELFTEST PASS",flush=True)

def archive(args):
    p=args.archive
    src=json.loads((p/"summary.json").read_text())
    req(src["scope"]=="ADAPTIVE49_CONDITIONAL_NONRESETTING_COMPACT_TAYLOR_LEDGER","source scope")
    initial={int(k):Q(v) for k,v in src["initial_y"].items()}
    T,final=OLD_REPLAY(src["ledger"],initial)
    req(T==Q(src["last_conditional_time"]) and final=={int(k):Q(v) for k,v in src["final_y"].items()},"old ledger replay")
    live=dict(initial);ledger=[];rows=[]
    for i,row in enumerate(src["ledger"]):
        macro=p/("macro_%02d"%i)
        req(cert.sha(macro/"accepted_endpoint.npz")==row["endpoint_sha256"],"endpoint source hash")
        a=json.loads((macro/"audit.json").read_text())
        fb=[{k:Q(v) for k,v in z.items()} for z in a["field_bounds"]]
        b,R=old.rates_for_prefix(fb,a["residual"],Q(row["fraction"]))
        req(b=={k:Q(v) for k,v in row["bounds"].items()} and R==Q(row["R_exact"]),"archived prefix replay")
        h=Q(row["t1"])-Q(row["t0"])
        j0,j1=Q(row["jump_L2_squared"]),Q(row["jump_curl_squared"])
        nxt={};chains={}
        for k,y in live.items():
            z=step_trial(b,R,k,y,h)
            if z is None:continue
            end=old.add_jump(Q(z["y_before_reanchor"]),k,j0,j1)
            z["y_after_reanchor"]=str(end);nxt[k]=end;chains[str(k)]=z
        if not nxt:break
        ledger.append(dict(row,chains=chains))
        live=nxt
        rows.append(dict(t=row["t1"],new={str(k):float(v) for k,v in live.items()},
                         old={k:float(Q(v["y_after_reanchor"])) for k,v in row["chains"].items()}))
    t,final=replay(ledger,initial)
    result=dict(scope="ADAPTIVE50_ARCHIVED_CONDITIONAL_COMPARISON",p=src["p"],
        source_sha256=cert.sha(p/"summary.json"),old_time=str(T),new_time=str(t),
        rows=rows,ledger=ledger,actual_R3_gate_entry="UNKNOWN",universal_regularity="UNKNOWN")
    args.out.mkdir(parents=True,exist_ok=False)
    old.dump(args.out/"summary.json",result)
    print("NS_ADAPTIVE50_ARCHIVE",json.dumps({k:v for k,v in result.items() if k!="ledger"}),flush=True)

def main():
    old.step_trial=step_trial;old.replay=replay;old.SCOPE=SCOPE
    if len(sys.argv)>1 and sys.argv[1]=="archive":
        a=argparse.ArgumentParser()
        a.add_argument("mode");a.add_argument("--archive",type=Path,required=True)
        a.add_argument("--out",type=Path,required=True)
        args=a.parse_args();selftest();archive(args)
    else:
        # old.main validates the bounded campaign parameters and calls
        # the upgraded self-test and step/replay functions.
        old.selftest=selftest
        old.main()

if __name__=="__main__":main()
