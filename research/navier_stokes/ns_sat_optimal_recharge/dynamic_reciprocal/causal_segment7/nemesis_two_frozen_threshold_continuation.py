"""Prepared native same-history continuation for the two frozen physical sign events.
No automatic launch: only terminal verified existing lane artifacts may be passed by caller.
Uses existing memory-bounded scalar Fourier diagnostics and exact same accepted history.
"""
import argparse, csv, hashlib, json, math, time
from pathlib import Path
import numpy as np
import nemesis_axial_prospective_replay as P
base=P.base;Grid=P.Grid;NU=P.NU
FORECAST={"original":{"target":.74,"point":.70427,"interval":[.693,.714],"event":"Kprime"},
          "second":{"target":1.05,"point":.97328,"interval":[.915,1.030],"event":"Db"}}
def observations(kind,t,T):
    if kind=="original":
        grid=[i*.005 for i in range(math.floor(t/.005)+1,math.ceil(T/.005)+1)]
        grid += [i*.002 for i in range(345,361)]
    else:
        grid=[i*.010 for i in range(math.floor(t/.01)+1,math.ceil(T/.01)+1)]
        grid += [i*.005 for i in range(182,208)]
    return sorted(set(round(q,10) for q in grid if t+1e-12<q<T-1e-12)|{T})
def run(a):
    assert a.kind in FORECAST
    meta=FORECAST[a.kind];T=meta["target"]
    out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    z=np.load(a.resume)
    assert float(z["nu"])==NU
    g0=Grid(int(z["n"]),a.workers);u0=z["u"];x=z["x"];t=float(z["t"])
    E0=float(z["E0"]);loss=float(z["loss"]);steps=int(z["steps"])
    assert abs(t-a.parent_t)<1e-12 and hashlib.sha256(u0.tobytes()).hexdigest()==a.expected_sha
    assert hashlib.sha256(x.tobytes()).hexdigest()==a.expected_pair
    assert a.n>=g0.n and a.n<=a.max_n and t<T
    g=Grid(a.n,a.workers);u=base.embed(u0,g0,g)
    del g0,u0,z
    dt=a.dt;rows=[];events=[];last={};max_tail=g.tail(u);transitions=[]
    def save(why):
        base.checkpoint(out,g,u,x,t,dt,loss,E0,steps,why)
        print("PAIR_SHA",t,hashlib.sha256(x.tobytes()).hexdigest(),flush=True)
    def observe():
        row=P.portable_floats(P.diag(g,u,x,t,loss,E0,dt,False))
        b,rho,Db=row["b"],row["rho"],row["Db"]
        row["K"]=rho*b*b/2
        row["Kprime"]=rho*b*(Db-b*b/2)
        theta=row["Theta"]
        if theta is not None:
            row["Kprime_theta"]=rho*b**3*(.5-theta)
            row["Db_theta"]=b*b*(1-theta)
            row["Kprime_identity_error"]=row["Kprime"]-row["Kprime_theta"]
            row["Db_identity_error"]=Db-row["Db_theta"]
            row["Theta_minus_half"]=theta-.5
            row["Theta_minus_one"]=theta-1
        else:
            row.update(Kprime_theta=None,Db_theta=None,Kprime_identity_error=None,Db_identity_error=None,Theta_minus_half=None,Theta_minus_one=None)
        for key in ("Kprime","Db","Theta_minus_half","Theta_minus_one","rawPressure","rawRate","crit_rate","b","H","Hprime"):
            v=row[key]
            if v is None or v==0:continue
            if key in last and last[key][1]*v<0:events.append(dict(key=key,bracket=[last[key][0],t],signs=[last[key][1],v]))
            last[key]=(t,v)
        rows.append(row)
        with (out/"trace.jsonl").open("a") as f:f.write(json.dumps(row)+"\n")
        keys=("t","n","dt","K","Kprime","Db","Theta","Kprime_theta","Db_theta","Kprime_identity_error","Db_identity_error","H","Hprime","P","D","E","Z","rho","q","b","Scrit","crit_rate","crit_pressure","crit_visc","crit_ang","crit_geom","rawPressure","rawRate","rawAngular","rawViscosity","longPressure","longViscosity","radial","B","A","tail","energy_error","energy_loss","grad_balance_error","material_accel_error","material_grad_error","hash","pairSha","speed_U","speed_V","axisResidual")
        print("TRACE",json.dumps({k:row[k] for k in keys}),flush=True)
    next_n={128:160,160:192,192:224,224:256}
    def refine(why):
        nonlocal g,u
        nn=next_n.get(g.n)
        if nn is None or nn>a.max_n:return False
        oldtail=g.tail(u);oldn=g.n
        save("pre-refine")
        gn=Grid(nn,a.workers);un=base.embed(u,g,gn)
        assert abs(gn.energy(un)[0]-g.energy(u)[0])<1e-11
        g,u=gn,un
        change=dict(t=t,from_n=oldn,to_n=nn,oldtail=oldtail,newtail=g.tail(u),why=why)
        transitions.append(change);print("REFINE",json.dumps(change),flush=True)
        return True
    observe();save("initial or resume")
    obs=observations(a.kind,t,T);idx=0;reason="target";start=time.monotonic()
    nextck=math.floor(t/.01+1e-8)*.01+.01
    while t<T-1e-12:
        if time.monotonic()-start>a.seconds:reason="wall_budget";break
        if g.tail(u)>=base.PRE:
            if not refine("accepted-stage prethreshold"):reason="spectral_capacity_prethreshold";break
        target=obs[idx];h=min(dt,target-t,T-t)
        if h<1e-13:idx+=1;continue
        result,err=P.step(g,u,x,h)
        if err:
            if err=="CFL":
                dt/=2;transitions.append(dict(t=t,dt=dt,why="CFL rejected, not accepted"))
                print("DT_HALVE",json.dumps(transitions[-1]),flush=True);continue
            if not refine("rejected trial not accepted: "+err):reason="spectral_capacity_rejected trial";break
            continue
        u,x,dL,sTail=result;t+=h;steps+=1;loss+=dL;max_tail=max(max_tail,sTail)
        if abs(t-target)<1e-11:t=target;observe();idx+=1
        if t>=nextck-1e-12:save("milestone");nextck+=.01
    if abs(rows[-1]["t"]-t)>1e-11:observe()
    save(reason)
    summary=dict(reason=reason,accepted=t,n=g.n,dt=dt,steps=steps,max_tail=max_tail,events=events,transitions=transitions,frozen_forecast=meta,first=rows[0],last=rows[-1])
    (out/"summary.json").write_text(json.dumps(summary,indent=2))
    print("DONE",json.dumps({k:v for k,v in summary.items() if k not in ("first","last")}),flush=True)
if __name__=="__main__":
    Grid.rhs=P.native_rhs;Grid.at=P.native_at
    p=argparse.ArgumentParser()
    p.add_argument("--kind",choices=tuple(FORECAST),required=True)
    p.add_argument("--n",type=int,required=True);p.add_argument("--dt",type=float,required=True)
    p.add_argument("--max-n",type=int,default=256);p.add_argument("--seconds",type=int,default=6600);p.add_argument("--workers",type=int,default=2)
    p.add_argument("--out",required=True);p.add_argument("--resume",required=True);p.add_argument("--parent-t",type=float,required=True)
    p.add_argument("--expected-sha",required=True);p.add_argument("--expected-pair",required=True)
    run(p.parse_args())
