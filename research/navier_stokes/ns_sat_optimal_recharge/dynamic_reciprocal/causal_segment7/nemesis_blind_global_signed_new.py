"""Preregistered blind new solenoidal periodic full-NS trajectories.
Forecast job evaluates ONLY initial full-Poisson tangent jets, no time integration.
Subsequent independent jobs verify frozen forecast bytes and initial coefficient SHA.
"""
import argparse,json,hashlib,math,time
from pathlib import Path
import numpy as np
import nemesis_exact_axial_angular_evasion as B

HORIZON=.60
OBS=.01
MODES=[(1,0,1),(0,1,1),(1,1,0),(2,-1,0),(1,0,-2),(0,2,1),(1,-1,1),(2,1,-1)]
SPECS=[
 dict(id="blind-GSH-01",seed="DRNAS-GSH-20261226-holdout-6719",nu=.015,pair=[[2,3,1],[9,1,5]]),
 dict(id="blind-GSH-02",seed="DRNAS-GSH-20261226-holdout-9823",nu=.025,pair=[[5,2,8],[1,7,3]]),
 dict(id="blind-GSH-03",seed="DRNAS-GSH-20261226-holdout-4357",nu=.008,pair=[[7,6,2],[2,1,9]]),
 dict(id="blind-GSH-04",seed="DRNAS-GSH-20261226-holdout-2191",nu=.04,pair=[[3,9,4],[8,2,6]])
]
EVENTS={"pressure":"pressure_prime","self":"self_prime","visc_direct":"visc_prime"}
GRIDS=[32,48]

def initial(g,s):
    u=np.zeros((3,g.n,g.n,g.n),complex)
    for k in MODES:
        key=(s["seed"]+":"+repr(k)).encode()
        raw=np.array([int(x)%17-8 for x in hashlib.sha256(key).digest()[:6]],dtype=float)
        kk=np.asarray(k,dtype=float);v=raw[:3]+1j*raw[3:]
        v-=kk*np.dot(kk,v)/np.dot(kk,kk)
        u[(slice(None),)+tuple(x%g.n for x in k)]=v
        u[(slice(None),)+tuple((-x)%g.n for x in k)]=v.conj()
    # Fix average kinetic energy at .75, independent of geometry or predictor.
    u*=math.sqrt(.75/g.energy(u)[0])
    assert np.max(abs(g.dotk(u)))<1e-12
    assert np.max(abs(u[:,~g.mask]))==0
    return u,np.array(s["pair"],float)*math.pi/8.

def hsh(x):return hashlib.sha256(x.tobytes()).hexdigest()
def canonical(x):return json.dumps(x,sort_keys=True,separators=(",",":"),allow_nan=False).encode()
def finite(row):return B.portable_floats(row)
def state(g,u,x,t,loss,E0,dt,full=False):return finite(B.diag(g,u,x,t,loss,E0,dt,full))

def forecast(f,df):
    # Frozen, modest tangent prediction; NOT a rigorous bound.
    if abs(f)<=1e-9:return dict(status="abstain_near_zero")
    if abs(df)<=1e-9 or f*df>=0:return dict(status="abstain_no_approach")
    tp=-f/df
    if not OBS<=tp<=HORIZON:return dict(status="abstain_outside_horizon",root=tp)
    hw=max(2*OBS,.25*tp)
    return dict(status="predict",root=tp,interval=[max(0.,tp-hw),min(HORIZON,tp+hw)],direction="plus_to_minus" if f>0 else "minus_to_plus")

def prepare(out):
    frozen=dict(protocol="GSH-blind-new-trajectory-v1",horizon=HORIZON,obs=OBS,modes=MODES,specs=SPECS,events=EVENTS,predictor="tangent at t=0 only; root -f/fprime, window ±max(.02,.25root), no future refit",initial_fields=[])
    for s in SPECS:
        B.NU=s["nu"]
        records={}
        rows={}
        for N in GRIDS:
            g=B.Grid(N,2);u,x=initial(g,s)
            row=state(g,u,x,0.,0.,g.energy(u)[0],.004,True)
            rows[N]=row
            records[str(N)]=dict(field=hsh(u),pair=hsh(x),values={k:row[k] for k in [*EVENTS,*EVENTS.values(),"H","Hprime","b","Db","Gamma","grad_rate","grad_balance_error","poisson_trace_error"]})
        err=max(abs(rows[32][key]-rows[48][key])/max(1.,abs(rows[48][key])) for key in [*EVENTS,*EVENTS.values()])
        assert err<1e-8,(s["id"],err)
        q=dict(id=s["id"],records=records,initial_jet_scaled_grid_disagreement=err,
               predictions={key:forecast(rows[32][key],rows[32][der]) for key,der in EVENTS.items()})
        print("FROZEN_FORECAST",json.dumps(q),flush=True);frozen["initial_fields"].append(q)
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    b=canonical(frozen);(out/"forecast.json").write_bytes(b);sha=hashlib.sha256(b).hexdigest();(out/"forecast.sha256").write_text(sha+"\n")
    print("FORECAST_SHA256",sha,flush=True)

def integrate(a):
    s=next(s for s in SPECS if s["id"]==a.id);B.NU=s["nu"]
    p=Path(a.forecast);b=p.read_bytes();sha=hashlib.sha256(b).hexdigest()
    assert p.with_name("forecast.sha256").read_text().strip()==sha
    frozen=json.loads(b);assert frozen["specs"]==SPECS and frozen["modes"]==[list(k) for k in MODES]
    assert frozen["events"]==EVENTS and frozen["obs"]==OBS and frozen["horizon"]==HORIZON
    f=next(r for r in frozen["initial_fields"] if r["id"]==s["id"])
    g=B.Grid(a.n,2);u,x=initial(g,s)
    assert hsh(u)==f["records"][str(a.n)]["field"] and hsh(x)==f["records"][str(a.n)]["pair"]
    print("FORECAST_ACCEPTED",json.dumps(dict(sha=sha,id=s["id"],lane=a.lane,initial_field=hsh(u),initial_pair=hsh(x),predictions=f["predictions"])),flush=True)
    out=Path(a.out);out.mkdir(parents=True,exist_ok=True);(out/"forecast.json").write_bytes(b)
    dt=a.dt;t=0.;loss=0.;steps=0;E0=g.energy(u)[0];rows=[];events={};last={};max_tail=g.tail(u);start=time.monotonic();reason="target"
    def observe():
        row=state(g,u,x,t,loss,E0,dt)
        for key in EVENTS:
            v=row[key]
            if key not in events and key in last and last[key][1]*v<0:
                t0,v0=last[key];events[key]=dict(bracket=[t0,t],signs=[v0,v],root=t0+(t-t0)*(-v0)/(v-v0),direction="plus_to_minus" if v0>0 else "minus_to_plus")
            if v!=0:last[key]=(t,v)
        keep=("t","n","dt","E","Z","A2","P","D","H","b","Db","rho","Gamma","pressure","self","visc_direct","grad_rate","grad_balance_error","grad_rate_native","poisson_trace_error","energy_error","tail","material_grad_error","hash","pairSha","crit_rate","rawPressure","rawRate")
        r={k:row[k] for k in keep};rows.append(r);print("BLIND_TRACE",json.dumps(r,allow_nan=False),flush=True)
        with (out/"trace.jsonl").open("a") as fp:fp.write(json.dumps(r)+"\n")
    observe();B.checkpoint(out,g,u,x,t,dt,loss,E0,steps,"frozen initial")
    nextobs=OBS
    while t<HORIZON-1e-12:
        if time.monotonic()-start>a.seconds:reason="wall_budget";break
        if g.tail(u)>=B.PRE:reason="spectral_capacity_prethreshold";break
        h=min(dt,HORIZON-t,nextobs-t)
        if h<1e-13:nextobs+=OBS;continue
        res,err=B.step(g,u,x,h)
        if err:
            if err=="CFL":
                dt/=2;print("CFL_HALVE",t,dt,flush=True);continue
            reason="rejected_trial_"+err;break
        u,x,dL,sTail=res;t+=h;steps+=1;loss+=dL;max_tail=max(max_tail,sTail)
        if abs(t-nextobs)<1e-11:
            t=nextobs;observe();nextobs+=OBS
    if abs(rows[-1]["t"]-t)>1e-11:observe()
    B.checkpoint(out,g,u,x,t,dt,loss,E0,steps,reason)
    scores={}
    for key,pred in f["predictions"].items():
        ev=events.get(key)
        if pred["status"]!="predict":score="abstain_event_seen" if ev else "abstain_no_event_seen"
        elif not ev:score="miss_no_event" if reason=="target" else "unresolved_censored"
        else:
            lo,hi=pred["interval"];r0,r1=ev["bracket"]
            score="hit_bracket_contained" if lo<=r0 and r1<=hi and ev["direction"]==pred["direction"] else "hit_bracket_overlap_only" if r1>=lo and r0<=hi and ev["direction"]==pred["direction"] else "miss_event"
        scores[key]=dict(prediction=pred,actual=ev,score=score)
    summary=dict(id=s["id"],lane=a.lane,forecast_sha=sha,accepted=t,reason=reason,initial_dt=a.dt,final_dt=dt,n=a.n,steps=steps,max_tail=max_tail,events=events,scores=scores,last=rows[-1])
    (out/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False))
    print("BLIND_DONE",json.dumps(summary,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--prepare",action="store_true");p.add_argument("--out",required=True);p.add_argument("--forecast");p.add_argument("--id");p.add_argument("--lane");p.add_argument("--n",type=int);p.add_argument("--dt",type=float);p.add_argument("--seconds",type=int,default=5400);a=p.parse_args()
    if a.prepare:prepare(a.out)
    else:integrate(a)
