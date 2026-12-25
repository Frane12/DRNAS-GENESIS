"""Same dense axial numerical history continuation from each immutable own parent.
Full H/Hprime and signed pressure/viscous/radial storage, b'' via full pressure time jet.
No forced reversal; fixed prior prediction untouched; no continuum certificate.
"""
import argparse,json,math,hashlib,time,tempfile,os,sys,gc
from pathlib import Path
import numpy as np
import nemesis_axial_prospective_replay as P
import nemesis_material_event_order3 as R
from nemesis_axial_native_pressure_transition import Grid,NU,portable_floats
base=P.base
def bjet(g,u,x):
    uh=u[:,:,:,:g.n//2+1]
    maxk2=0
    for i,kx in enumerate(g.f):
        k2=kx*kx+g.f[:,None]**2+np.arange(g.n//2+1)[None,:]**2;active=np.any(uh[:,i]!=0,axis=0)
        if active.any():maxk2=max(maxk2,int(k2[active].max()))
    K=math.isqrt(maxk2)+(math.isqrt(maxk2)**2<maxk2);assert K<=g.cut
    with tempfile.TemporaryDirectory(prefix="axial-bjet-",dir=os.environ.get("RUNNER_TEMP")) as td:
        fs,ps=R.recurse(g,uh,NU,td,K,order=1);ep=[]
        for X in x:
            U=R.veval(fs[0],X)
            ap=-R.moment(ps[0],X,grad=True);av=NU*R.veval(fs[0],X,lap=True)
            jp=-R.moment(ps[1],X,grad=True)-R.moment(ps[0],X,(U,),grad=True)
            jv=NU*(R.veval(fs[1],X,lap=True)+R.veval(fs[0],X,(U,),lap=True))
            ep.append(dict(U=U,ap=ap,av=av,jp=jp,jv=jv))
        pads=[p.shape[0] for p in ps];del fs,ps
    y=x[0]-x[1];rho=np.linalg.norm(y);n=y/rho;d=ep[0]["U"]-ep[1]["U"];q=n@d;b=-q/rho;v=d-q*n;nd=v/rho
    dp=ep[0]["ap"]-ep[1]["ap"];dv=ep[0]["av"]-ep[1]["av"];da=dp+dv
    jp=ep[0]["jp"]-ep[1]["jp"];jv=ep[0]["jv"]-ep[1]["jv"]
    qprime=n@da+v@v/rho
    bprime=b*b-nd@nd-n@da/rho
    vp=da-qprime*n-q*nd;ndp=vp/rho-v*q/rho**2
    selfterm=2*b*bprime;angular=-2*nd@ndp
    pressure=-(nd@dp+n@jp)/rho+(n@dp)*q/rho**2
    viscosity=-(nd@dv+n@jv)/rho+(n@dv)*q/rho**2
    bsecond=selfterm+angular+pressure+viscosity
    return dict(bjet_K=K,bjet_pressure_pads=pads,bjet_b=float(b),bjet_Db=float(bprime),bsecond=float(bsecond),bsecond_self=float(selfterm),bsecond_angular=float(angular),bsecond_pressure=float(pressure),bsecond_visc=float(viscosity),longPressurePrime=float(nd@dp+n@jp),longViscosityPrime=float(nd@dv+n@jv),pressure_jerk_U=ep[0]["jp"].tolist(),pressure_jerk_V=ep[1]["jp"].tolist(),visc_jerk_U=ep[0]["jv"].tolist(),visc_jerk_V=ep[1]["jv"].tolist())
def run(a):
    out=Path(a.out);out.mkdir(exist_ok=True,parents=True)
    z=np.load(a.resume);assert float(z['nu'])==NU
    g0=Grid(int(z['n']),a.workers);u0=z['u'];x=z['x'];t=float(z['t']);loss=float(z['loss']);E0=float(z['E0']);steps=int(z['steps'])
    assert hashlib.sha256(u0.tobytes()).hexdigest()==a.expected_sha
    assert hashlib.sha256(x.tobytes()).hexdigest()==a.expected_pair
    assert abs(t-a.start_t)<1e-12
    assert a.n>=g0.n;g=Grid(a.n,a.workers);u=base.embed(u0,g0,g);del g0,u0,z
    dt=a.dt;rows=[];transitions=[];last={};events=[];max_tail=g.tail(u)
    checkpoints=[];action={k:0. for k in ["crit_pressure","crit_visc","crit_ang","radial","crit_rate","longPressure","longViscosity","bsecond_pressure","bsecond_visc"]}
    def checkpoint(why):
        p=base.checkpoint(out,g,u,x,t,dt,loss,E0,steps,why)
        checkpoints.append(str(p));print("PAIR_SHA",t,hashlib.sha256(x.tobytes()).hexdigest(),flush=True)
    def observe():
        row=portable_floats(P.diag(g,u,x,t,loss,E0,dt,False))
        v=bjet(g,u,x);row.update(v);row["bjet_Db_difference"]=v["bjet_Db"]-row["Db"]
        assert abs(row["bjet_Db_difference"])<1e-7*max(1.,abs(row["Db"])),row["bjet_Db_difference"]
        if rows:
            h=t-rows[-1]["t"]
            for k in action:action[k]+=.5*h*(row[k]+rows[-1][k])
        row["sampled_cumulative_actions"]=dict(action)
        row["sampled_stock_residual"]=row["Scrit"]-(rows[0]["Scrit"] if rows else row["Scrit"])-action["crit_rate"]
        for key in ["rawPressure","rawRate","Hprime","H","crit_rate","longPressure","Db","b","bsecond","grad_rate"]:
            v=row[key]
            if key in last and last[key][1]*v<0:events.append(dict(key=key,bracket=[last[key][0],t],signs=[last[key][1],v]))
            if v!=0:last[key]=(t,v)
        rows.append(row)
        with (out/"trace.jsonl").open("a") as f:f.write(json.dumps(row)+"\n")
        keys=("t","n","dt","H","Hprime","P","D","E","Z","Gamma","rawPressure","rawRate","rawAngular","rawViscosity","Scrit","crit_rate","crit_pressure","crit_visc","crit_ang","crit_geom","radial","longPressure","longViscosity","longPressurePrime","longViscosityPrime","rho","q","b","Db","bsecond","bsecond_self","bsecond_angular","bsecond_pressure","bsecond_visc","bjet_K","bjet_pressure_pads","bjet_Db_difference","Theta","B","A","tail","energy_error","energy_loss","grad_balance_error","material_accel_error","material_grad_error","hash","pairSha","speed_U","speed_V","axisResidual","sampled_cumulative_actions","sampled_stock_residual")
        print("TRACE",json.dumps({k:row[k] for k in keys}),flush=True)
    def refine(why):
        nonlocal g,u
        if g.n>=a.max_n:return False
        old=g;g=Grid(min(g.n+32,a.max_n),a.workers);u=base.embed(u,old,g);del old;gc.collect()
        transitions.append(dict(t=t,n=g.n,dt=dt,why=why));print("SPATIAL_REFINE",json.dumps(transitions[-1]),flush=True)
        return True
    observe();checkpoint("initial or resume")
    obs=[round(i*.002,9) for i in range(math.ceil((t+1e-10)/.002),math.floor((a.T+1e-10)/.002)+1)]
    if not obs or abs(obs[-1]-a.T)>1e-12:obs.append(a.T)
    idx=0;reason="target";start=time.monotonic()
    while t<a.T-1e-12:
        if time.monotonic()-start>a.seconds:reason="wall_budget";break
        if g.tail(u)>=base.PRE:
            if refine("accepted field prethreshold"):continue
            reason="spectral_capacity_prethreshold";break
        target=obs[idx];h=min(dt,target-t,a.T-t)
        if h<1e-13:idx+=1;continue
        result,err=P.step(g,u,x,h)
        if err:
            if err=="CFL":
                dt/=2;transitions.append({"t":t,"dt":dt,"why":"CFL rejected, not accepted"});print("DT_HALVE",json.dumps(transitions[-1]),flush=True);continue
            if refine("rejected trial not accepted: "+err):continue
            reason="rejected trial not accepted: "+err;break
        u,x,dL,sTail=result;t+=h;steps+=1;loss+=dL;max_tail=max(max_tail,sTail)
        if abs(t-target)<1e-11:
            t=target;observe()
            if any(abs(t-c)<1e-12 for c in [.60,.62,.64]):checkpoint("frozen continuation holdpoint")
            idx+=1
    if abs(rows[-1]["t"]-t)>1e-11:observe()
    checkpoint(reason)
    summary=dict(reason=reason,accepted=t,n=g.n,dt=dt,steps=steps,max_tail=max_tail,events=events,transitions=transitions,forecast_interval=[.585,.592],forecast_point=.5882951840697401,first=rows[0],last=rows[-1],sampled_cumulative_actions=action,sampled_stock_residual=rows[-1]["sampled_stock_residual"])
    (out/"summary.json").write_text(json.dumps(summary,indent=2));print("DONE",json.dumps({k:v for k,v in summary.items() if k not in ("first","last")}),flush=True)
if __name__=="__main__":
    Grid.rhs=P.native_rhs;Grid.at=P.native_at
    p=argparse.ArgumentParser()
    p.add_argument("--n",type=int,required=True);p.add_argument("--max-n",type=int,default=256);p.add_argument("--dt",type=float,required=True);p.add_argument("--T",type=float,default=.64);p.add_argument("--seconds",type=int,default=6500);p.add_argument("--workers",type=int,default=2);p.add_argument("--out",required=True);p.add_argument("--resume",required=True);p.add_argument("--start-t",type=float,required=True);p.add_argument("--expected-sha",required=True);p.add_argument("--expected-pair",required=True);run(p.parse_args())
