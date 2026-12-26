"""Actual frozen GSH numerical convergence replay and native continuation.
No new forecasts. N64 exact embedding of native N48 initial field or accepted checkpoint.
"""
import argparse,json,hashlib,math,time
from pathlib import Path
import numpy as np
import nemesis_blind_global_signed_new as F
B=F.B

def integrate(a):
    s=next(s for s in F.SPECS if s["id"]==a.id);B.NU=s["nu"]
    p=Path(a.forecast);b=p.read_bytes();sha=hashlib.sha256(b).hexdigest()
    assert sha=="0762e9a8ca51462eb04347cb49268b7a835d8edf6710e8a981da89d04816f44d"
    assert p.with_name("forecast.sha256").read_text().strip()==sha
    frozen=json.loads(b);assert frozen["specs"]==F.SPECS and frozen["modes"]==[list(k) for k in F.MODES] and frozen["events"]==F.EVENTS
    f=next(r for r in frozen["initial_fields"] if r["id"]==s["id"])
    g0=B.Grid(48,2);u0,x0=F.initial(g0,s)
    assert F.hsh(u0)==f["records"]["48"]["field"] and F.hsh(x0)==f["records"]["48"]["pair"]
    g=B.Grid(64,2);u=B.embed(u0,g0,g);x=x0.copy()
    t=0.;loss=0.;steps=0;E0=g.energy(u)[0];rows=[];events={};last={};prior_meta=None
    assert abs(g.energy(u)[0]-g0.energy(u0)[0])<1e-13
    out=Path(a.out);out.mkdir(parents=True,exist_ok=True);(out/"forecast.json").write_bytes(b)
    if a.previous:
        pp=Path(a.previous);summ=json.loads((pp/"summary.json").read_text())
        assert summ["id"]==s["id"] and summ["lane"]=="spatial" and summ["n"]==48 and summ["forecast_sha"]==sha
        oldrows=[json.loads(l) for l in (pp/"trace.jsonl").read_text().splitlines() if l.strip()]
        assert oldrows and abs(oldrows[-1]["t"]-summ["accepted"])<1e-12
        name="t%.8f_N48"%summ["accepted"];file=pp/(name+".npz")
        archived=hashlib.sha256(file.read_bytes()).hexdigest()
        assert (pp/(name+".sha256")).read_text().split()[0]==archived
        z=np.load(file);assert int(z["n"])==48 and float(z["nu"])==s["nu"]
        native=z["u"];x=z["x"];t=float(z["t"]);loss=float(z["loss"]);steps=int(z["steps"]);E0=float(z["E0"])
        assert abs(t-summ["accepted"])<1e-12
        assert F.hsh(native)==oldrows[-1]["hash"] and F.hsh(x)==oldrows[-1]["pairSha"]
        u=B.embed(native,g0,g)
        assert abs(g.energy(u)[0]-g0.energy(native)[0])<1e-12
        # The previous actual trace carries observed events and sampled sign history.
        rows=oldrows;events=summ["events"].copy()
        for row in rows:
            for key in F.EVENTS:
                if row[key]!=0:last[key]=(row["t"],row[key])
        (out/"trace.jsonl").write_text("\n".join(json.dumps(r) for r in rows)+"\n")
        # Independent reconstruction of the same field after exact Fourier embedding:
        parity=F.state(g,u,x,t,loss,E0,a.dt)
        errs={key:abs(parity[key]-rows[-1][key])/max(1.,abs(rows[-1][key])) for key in [*F.EVENTS,"Gamma","grad_rate","H","b","Db","rho"]}
        assert max(errs.values())<1e-8,errs
        prior_meta=dict(old_t=t,old_n=48,old_field_sha=F.hsh(native),old_pair_sha=F.hsh(x),old_checkpoint_sha=archived,old_max_tail=summ["max_tail"],old_steps=steps,old_reason=summ["reason"],embedded_field_sha=F.hsh(u),parity=errs)
        print("RESUME_PARITY",json.dumps(prior_meta),flush=True)
    print("FORECAST_ACCEPTED",json.dumps(dict(sha=sha,id=s["id"],lane=a.lane,initial_t=t,field=F.hsh(u),pair=F.hsh(x),predictions=f["predictions"],prior=prior_meta)),flush=True)
    dt=a.dt;max_tail=g.tail(u);start=time.monotonic();reason="target";newsteps=0;prev_steps=steps
    def observe():
        row=F.state(g,u,x,t,loss,E0,dt)
        for key in F.EVENTS:
            v=row[key]
            if key not in events and key in last and last[key][1]*v<0:
                t0,v0=last[key];events[key]=dict(bracket=[t0,t],signs=[v0,v],root=t0+(t-t0)*(-v0)/(v-v0),direction="plus_to_minus" if v0>0 else "minus_to_plus")
            if v!=0:last[key]=(t,v)
        keep=("t","n","dt","E","Z","A2","P","D","H","b","Db","rho","Gamma","pressure","self","visc_direct","grad_rate","grad_balance_error","grad_rate_native","poisson_trace_error","energy_error","tail","material_grad_error","hash","pairSha","crit_rate","rawPressure","rawRate")
        r={k:row[k] for k in keep};rows.append(r);print("FOLLOWUP_TRACE",json.dumps(r,allow_nan=False),flush=True)
        with (out/"trace.jsonl").open("a") as fp:fp.write(json.dumps(r)+"\n")
    if not a.previous:observe()
    B.checkpoint(out,g,u,x,t,dt,loss,E0,steps,"embedded frozen initial or accepted native N48 resume")
    nextobs=(math.floor(t/F.OBS+1e-8)+1)*F.OBS
    while t<F.HORIZON-1e-12:
        if time.monotonic()-start>a.seconds:reason="wall_budget";break
        if g.tail(u)>=B.PRE:reason="spectral_capacity_prethreshold";break
        h=min(dt,F.HORIZON-t,nextobs-t)
        if h<1e-13:nextobs+=F.OBS;continue
        res,err=B.step(g,u,x,h)
        if err:
            if err=="CFL":
                dt/=2;print("CFL_HALVE",t,dt,flush=True);continue
            reason="rejected_trial_"+err;break
        u,x,dL,sTail=res;t+=h;steps+=1;newsteps+=1;loss+=dL;max_tail=max(max_tail,sTail)
        if abs(t-nextobs)<1e-11:
            t=nextobs;observe();nextobs+=F.OBS
    if abs(rows[-1]["t"]-t)>1e-11:observe()
    B.checkpoint(out,g,u,x,t,dt,loss,E0,steps,reason)
    scores={}
    for key,pred in f["predictions"].items():
        ev=events.get(key)
        if pred["status"]!="predict":score="abstain_event_seen" if ev else "abstain_no_event_seen"
        elif not ev:score="miss_elapsed_window_no_sampled_crossing" if t>=pred["interval"][1] else "unresolved_censored"
        else:
            lo,hi=pred["interval"];r0,r1=ev["bracket"]
            score="hit_bracket_contained" if lo<=r0 and r1<=hi and ev["direction"]==pred["direction"] else "hit_bracket_overlap_only" if r1>=lo and r0<=hi and ev["direction"]==pred["direction"] else "miss_event"
        scores[key]=dict(prediction=pred,actual=ev,score=score)
    summary=dict(id=s["id"],lane=a.lane,forecast_sha=sha,accepted=t,reason=reason,initial_dt=a.dt,final_dt=dt,n=64,steps=steps,newsteps=newsteps,prior=prior_meta,max_tail_new=max_tail,events=events,scores=scores,last=rows[-1])
    (out/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False))
    print("FOLLOWUP_DONE",json.dumps(summary,allow_nan=False),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",required=True);p.add_argument("--forecast",required=True);p.add_argument("--id",required=True);p.add_argument("--lane",required=True);p.add_argument("--dt",type=float,required=True);p.add_argument("--previous");p.add_argument("--seconds",type=int,default=5400);integrate(p.parse_args())
