#!/usr/bin/env python3
"""IRS-36: one adaptive bulk campaign, multiple certificate strategies.

No changed PDE, no reset of the carried error, no skipping failed intervals.
Each candidate is generated and replayed by IRS-34 or IRS-35. Only a
connected, replayed prefix can be committed. A checkpoint is a rational
certificate archive, not a floating numerical restart. Scope: specified
periodic datum, research-only; UNKNOWN remains a valid outcome.
"""
import argparse,gzip,json,math,time
from pathlib import Path
from fractions import Fraction as Q
from types import SimpleNamespace
import irs34_numeric_reference as base
import irs35_physics_reference as phys
import irs32_integral_certificate as prev
import irs29_taylor_harmonic_bridge as local
import irs37_adaptive_handoff as handoff
from integration import ns60,ns61,ns_fourier as ns
import ns_sat_relation_gate05 as logic

def relation_gate(out,name,margin,strict=True):
    # Typed local variable s represents a replay-derived rational slack.
    b=logic.eq(s=1,constant=-margin);c=logic.row(strict,s=1)
    a=logic.decide(out,name+'_premises',b,10)
    if a['status']!='SAT':return dict(verdict='UNKNOWN',premises=a)
    yes=logic.decide(out,name+'_claim',b+[c],10)
    no=logic.decide(out,name+'_negation',b+[logic.negate(c)],10)
    return dict(margin=str(margin),verdict={('SAT','UNSAT'):'ENTAILED_SCOPED',('UNSAT','SAT'):'REFUTED_SCOPED'}.get((yes['status'],no['status']),'UNKNOWN'),premises=a,claim=yes,negation=no)

def authorize(out,cert,state,x,i,result,n,check):
    # Reconstruct the rational certificate once more before publication.
    assert base.replay(cert,state,x,i,check)==result
    next_state,carried,end=result;ep=cert['endpoint']
    assert cert['start']==i and Q(cert['incoming_H1'])==x
    assert Q(cert['proof']['initial_H1_error_upper'])==x
    assert end==i+len(cert['steps']) and end<=i+n
    assert Q(ep['carried_H1_error_upper'])==carried
    bound=Q(cert['proof']['endpoint_H1_error_upper']);jump=Q(ep['handoff_H1_jump_upper'])
    assert bound>=0 and jump>=0
    gdir=out/'native_gate';gdir.mkdir(exist_ok=True)
    prefix='patch_%04d'%i
    advancement=relation_gate(gdir,prefix+'_advance',Q(end-i))
    handoff=relation_gate(gdir,prefix+'_handoff',carried-bound-jump,False)
    tail=relation_gate(gdir,prefix+'_tail',Q(1,3)-min(Q(ep['critical_A_before_rounding_upper']),Q(ep['critical_A_after_rounding_upper'])))
    assert tail['verdict'] in ('ENTAILED_SCOPED','REFUTED_SCOPED') and (tail['verdict']=='ENTAILED_SCOPED')==ep['tail_gate']
    receipt=dict(start=i,end=end,incoming=str(x),endpoint_error=str(bound),rounding_jump=str(jump),carried=str(carried),advancement=advancement,handoff=handoff,tail=tail,scope='IRS37 replayed exact certificate; specified periodic datum only')
    assert advancement['verdict']==handoff['verdict']=='ENTAILED_SCOPED'
    logic.dump(gdir/(prefix+'.json'),receipt)
    print('NS_ORCH06_IRS_GATE '+json.dumps(receipt),flush=True)
    return receipt

ROOT=prev.ROOT
FINE=prev.FINE
# All configurations retain viscosity and the full exact residual.
CONFIGS={
    "heat48":dict(engine="physics",policy="numeric",degree=6,limit=48,grid=32,cut=16,extra=4),
    "num48":dict(engine="plain",policy="numeric",degree=6,limit=48,grid=32,cut=16,extra=4),
    "taylor48":dict(engine="plain",policy="baseline",degree=6,limit=48,grid=32,cut=16,extra=4),
    "heatT48":dict(engine="physics",policy="baseline",degree=6,limit=48,grid=32,cut=9,extra=4),
    "heat64":dict(engine="physics",policy="numeric",degree=6,limit=64,grid=32,cut=25,extra=8),
    "num64":dict(engine="plain",policy="numeric",degree=6,limit=64,grid=32,cut=25,extra=8),
    "taylor64":dict(engine="plain",policy="baseline",degree=6,limit=64,grid=32,cut=25,extra=8),
    "heatT64":dict(engine="physics",policy="baseline",degree=6,limit=64,grid=32,cut=25,extra=8),
    "num36":dict(engine="plain",policy="numeric",degree=4,limit=36,grid=24,cut=9,extra=4),
    "heat36":dict(engine="physics",policy="numeric",degree=4,limit=36,grid=24,cut=9,extra=4),
    "control":dict(engine="physics",policy="numeric",degree=4,limit=24,grid=24,cut=9,extra=4),
}
ROUTES={
    "balanced":("heat48","num48","taylor48","heatT48","num64","heat64","heatT64","taylor64","num36","heat36"),
    "spectral":("num64","heat64","taylor64","heatT64","num48","heat48","taylor48","heatT48","num36","heat36"),
    "taylor":("heatT48","taylor48","heatT64","taylor64","heat48","num48","heat64","num64","num36","heat36"),
    "control":("control","num36","heat36"),
}

class AttemptBudget(Exception):pass

def time_at(i):
    return -2*math.log(float(prev.z_at(i)))

def rank(result,index):
    # Compare only equal physical endpoints when ranking errors.
    # A verified sufficient tail criterion always has priority.
    state,x,i=result[0];info=result[1]
    return (not info["tail_gate"],-i,x,
        min(Q(info["critical_A_before_rounding_upper"]),Q(info["critical_A_after_rounding_upper"])),index)

def promote(names,best):
    return tuple(dict.fromkeys((best,)+tuple(names)))

def atomic_json(path,obj):
    tmp=path.with_suffix(".tmp")
    tmp.write_text(json.dumps(obj,indent=2))
    tmp.replace(path)

def archive(path,cert):
    tmp=path.with_suffix(".tmp")
    with gzip.open(tmp,"wt") as f:json.dump(cert,f,separators=(",",":"))
    tmp.replace(path)

def restore(out,state,x,i,check):
    """Reconstruct the entire chain from original initial data, not its summary."""
    count=0;last=None
    for path in sorted(out.glob("patch-*.json.gz")):
        check()
        if path.name!=f"patch-{i:04d}.json.gz":
            raise ArithmeticError("noncontiguous checkpoint filename")
        with gzip.open(path,"rt") as f:cert=json.load(f)
        state,x,i=base.replay(cert,state,x,i,check)
        count+=1;last=cert["endpoint"]
    return state,x,i,count,last

def selftest():
    phys.selftest();handoff.selftest()
    dummy=dict(tail_gate=False,critical_A_before_rounding_upper="2",critical_A_after_rounding_upper="3")
    result=lambda i,x:(({},Q(x),i),dummy,{})
    assert rank(result(10,"1"),0)<rank(result(9,"1/100"),1)
    assert rank(result(10,"1/2"),1)<rank(result(10,"1"),0)
    assert promote(("a","b","c"),"b")==("b","a","c")
    assert time_at(154)>=.146 and time_at(336)>=.334 and time_at(494)>=.512

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--case",type=int,choices=(0,1,2),required=True)
    p.add_argument("--route",choices=tuple(ROUTES),required=True)
    p.add_argument("--matrix",type=int,choices=(1,2),default=2)
    p.add_argument("--goal",type=int,default=FINE)
    p.add_argument("--window",type=int,choices=(8,16,32),default=32)
    p.add_argument("--seconds",type=int,default=9600)
    p.add_argument("--attempt-seconds",type=int,default=720)
    p.add_argument("--handoff-policy",choices=("fixed","adaptive","maximal"),default="fixed")
    p.add_argument("--handoff-max",type=int,choices=(64,72,80,88),default=88)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--resume",action="store_true")
    p.add_argument("--replay-only",action="store_true")
    a=p.parse_args()
    if not 0<a.goal<=FINE or a.seconds<60 or a.attempt_seconds<30:
        p.error("invalid time budget or goal")
    if a.window>FINE: p.error("invalid window")
    start=time.monotonic(); deadline=start+a.seconds
    def check():
        if time.monotonic()>=deadline:raise TimeoutError("bulk wall budget")
    selftest()
    task=json.loads((ROOT/"research/challenges/DRNAS_IRS_19_TEMPORAL.json").read_text())["task"]["tasks"][a.case]
    _,order,w=ns.parse(task);assert order==3
    state=ns.initial(w);x=Q(0);i=0
    a.out.mkdir(parents=True,exist_ok=True)
    if a.resume or a.replay_only:
        p.error('ORCH06 fresh gated runs only; legacy archive import is not implemented')
    summary=a.out/"summary.json"; digest=ns61.digest(task)
    names=ROUTES[a.route];patch_count=0;last=None
    report=dict(case=a.case,route=a.route,task_sha256=digest,goal=a.goal,
        target_time_approx=time_at(a.goal),handoff_policy=a.handoff_policy,handoff_max=a.handoff_max,
        certified_fine_steps=0,endpoint_z="1",
        endpoint_time_approx=0.,carried_H1_error_upper="0",attempts=[],patches=[],
        milestones=[],verdict="UNKNOWN",registered_nhc_certificate=False,
        universal_regularity="UNKNOWN",scope="specified unforced periodic initial datum only")
    if a.resume or a.replay_only:
        if not summary.exists():raise ValueError("checkpoint summary missing")
        old=json.loads(summary.read_text())
        if old.get("task_sha256")!=digest:raise ArithmeticError("checkpoint task mismatch")
        if not a.replay_only and old.get("route")!=a.route:raise ValueError("checkpoint route mismatch")
        state,x,i,patch_count,last=restore(a.out,state,x,i,check)
        if i<old["certified_fine_steps"]:raise ArithmeticError("checkpoint archive incomplete")
        if i==old["certified_fine_steps"] and x!=Q(old["carried_H1_error_upper"]):
            raise ArithmeticError("checkpoint summary disagrees with archive")
        if a.replay_only:
            if i!=old["certified_fine_steps"]:raise ArithmeticError("checkpoint summary stale")
            print("IRS36_ARCHIVE_REPLAY "+json.dumps(dict(steps=i,patches=patch_count,carried_H1=str(x),
                tail_gate=bool(last and last["tail_gate"]))),flush=True)
            return
        report.update(attempts=old.get("attempts",[]),patches=old.get("patches",[]),
            resumed_from=i,replayed_checkpoint_patches=patch_count)
        if report["patches"]:names=promote(names,report["patches"][-1]["model"])
    elif summary.exists() or list(a.out.glob("patch-*.json.gz")):
        raise ValueError("use fresh directory or --resume")
    preferred=a.window
    def refresh():
        report.update(certified_fine_steps=i,endpoint_z=str(prev.z_at(i)),
            endpoint_time_approx=time_at(i),carried_H1_error_upper=str(x),
            milestones=[m for m in (154,336,494,860,FINE) if i>=m],
            elapsed_s=time.monotonic()-start)
        if last:
            report["critical_A_upper"]=str(min(Q(last["critical_A_before_rounding_upper"]),
                Q(last["critical_A_after_rounding_upper"])))
        atomic_json(summary,report)
    if last and last["tail_gate"]:report["verdict"]="REPLAYED_RESEARCH_BRIDGE"
    elif i>=a.goal:report["verdict"]="REPLAYED_FINITE_PREFIX"
    refresh()
    try:
        while i<a.goal and report["verdict"]=="UNKNOWN":
            check()
            n=min(preferred,1<<((a.goal-i).bit_length()-1))
            advanced=False
            while n>=1 and not advanced:
                check();best=None;round_rows=[]
                # Evaluate from identical incoming state and error. The first
                # satisfactory candidate becomes the incumbent. Compare others
                # if it is weak, near the error barrier, or on periodic audits.
                for index,name in enumerate(names):
                    check()
                    if best is not None:
                        _,br=best
                        _,bx,bi=br[0]
                        good=(bi==i+n and bx<=max(Q(1,100),x*Q(3,2)))
                        if br[1]["tail_gate"] or (good and index>=2 and patch_count%4!=0):
                            break
                        if good and index>=3:break
                    conf=SimpleNamespace(matrix=a.matrix,handoff_policy=a.handoff_policy,
                        handoff_max=a.handoff_max,**CONFIGS[name])
                    incoming_pairs=len(state)//2
                    # Preserve every carried mode in the starting state. A
                    # larger handoff can require a smaller temporal degree to
                    # stay inside the exhaustive convolution work budget.
                    if conf.policy=="numeric" and incoming_pairs>conf.limit:
                        upper_pairs=incoming_pairs+max(2,conf.limit//8)
                        if (2*upper_pairs*(conf.degree+1))**2>ns60.PAIR_LIMIT:
                            conf.degree=4
                    local_deadline=min(deadline,time.monotonic()+a.attempt_seconds)
                    def attempt_check():
                        check()
                        if time.monotonic()>=local_deadline:raise AttemptBudget("model attempt budget")
                    print("IRS36_ATTEMPT "+json.dumps(dict(start=i,requested=n,model=name,
                        incoming_H1=str(x),time_approx=time_at(i))),flush=True)
                    record=dict(start=i,requested=n,model=name,actual_degree=conf.degree,
                        incoming_pairs=incoming_pairs,handoff_policy=conf.handoff_policy)
                    try:
                        fn=phys.patch if conf.engine=="physics" else base.patch
                        result,info,cert=fn(state,x,i,n,conf,attempt_check)
                        record.update(completed=info.get("completed",0),
                            screened=info.get("screen",{}).get("screened",0),
                            failures=info.get("failure") or
                                [v.get("failure") for v in info.get("candidates",[]) if v.get("failure")])
                        if result is not None:
                            _,bx,bi=result
                            record.update(end=bi,carried_H1=str(bx),tail_gate=info["tail_gate"],
                                candidate=info.get("candidate",name),replayed=True,
                                handoff_selection=info.get("handoff_selection"))
                            br=(result,info,cert,name)
                            key=rank(br,index)
                            if best is None or key<best[0]:best=(key,br)
                    except (ns.WorkLimit,AttemptBudget) as exc:
                        record.update(status=type(exc).__name__,reason=str(exc))
                    except TimeoutError as exc:
                        record.update(status="BULK_BUDGET",reason=str(exc))
                    round_rows.append(record);report["attempts"].append(record);refresh()
                    print("IRS36_RESULT "+json.dumps(record),flush=True)
                    if best is not None and best[1][1]["tail_gate"]:break
                    if time.monotonic()>=deadline:break
                if best is None:
                    if time.monotonic()>=deadline:raise TimeoutError("bulk wall budget")
                    print("IRS36_REDUCE_WINDOW "+json.dumps(dict(start=i,rejected_window=n,
                        models=len(round_rows))),flush=True)
                    n//=2;continue
                _,(result,info,cert,name)=best
                new_state,new_x,new_i=result
                if not i<new_i<=i+n:raise ArithmeticError("nonadvancing candidate")
                # IRS34/35 already reconstructed and replayed this exact
                # witness. Persist it before modifying the in-memory state.
                receipt=authorize(a.out,cert,state,x,i,result,n,check)
                archive(a.out/f"patch-{i:04d}.json.gz",cert)
                last=cert["endpoint"]
                report["patches"].append(dict(start=i,end=new_i,model=name,
                    candidate=info.get("candidate",name),requested=n,carried_H1=str(new_x),
                    handoff_H1=last["handoff_H1_jump_upper"],tail_gate=last["tail_gate"],
                    compared_models=len(round_rows),replayed=True,native_gate=receipt,
                    handoff_selection=info.get("handoff_selection")))
                state,x,i=result;patch_count+=1;advanced=True
                names=promote(names,name)
                if last["tail_gate"]:report["verdict"]="REPLAYED_RESEARCH_BRIDGE"
                elif i>=a.goal:report["verdict"]="REPLAYED_FINITE_PREFIX"
                refresh()
                print("IRS36_PATCH "+json.dumps(dict(end=i,time_approx=time_at(i),model=name,
                    carried_H1=str(x),tail_gate=last["tail_gate"],replayed=True,
                    milestones=report["milestones"],handoff=info.get("handoff_selection"))),flush=True)
                preferred=min(a.window,2*n) if info["completed"]==n else max(1,n//2)
            if not advanced:
                report["stop_reason"]="NO_ACCEPTED_MODEL_AT_MINIMUM_WINDOW";break
    except TimeoutError as exc:report["stop_reason"]=str(exc)
    refresh()
    print("IRS36_SUMMARY "+json.dumps({k:v for k,v in report.items()
        if k not in ("attempts","patches")}),flush=True)
if __name__=="__main__":main()
