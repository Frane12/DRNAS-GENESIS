"""Resume all original blind lanes only from independently verified binary bytes.
Frozen original forecasts/events are copied exactly; no model refit. Physical time
continues from stored pair position and full Fourier field. Adaptive refinement
is an exact mode embedding; no accepted underresolved steps.
"""
import argparse,json,math,hashlib,time
from pathlib import Path
import numpy as np
import nemesis_pressure_history_continuation as m
import nemesis_pressure_event_tangent as pilot
from nemesis_pressure_blind_panel import EVENTS,MARGIN

def sha(b):return hashlib.sha256(b).hexdigest()
def run(e,root,outbase,workers,maxn,target,seconds):
 cp=root/e['name'];sf=cp.with_name('summary.json')
 assert sha(cp.read_bytes())==e['npz_sha'] and sha(sf.read_bytes())==e['summary_sha']
 original=json.loads(sf.read_text())
 z=np.load(cp,allow_pickle=False);u=z['u'];x=z['x'];t=float(z['t']);nu=float(z['nu'])
 assert t==e['t'] and sha(u.tobytes())==e['field_sha'] and sha(x.tobytes())==e['x_sha']
 assert t==original['accepted'] and e['field_sha']==original['field_sha']
 m.NU=nu;g=m.Grid(e['n'],workers);y=(u,x,np.zeros_like(u),np.zeros_like(x))
 assert np.max(abs(g.dotk(u)))<1e-10
 out=Path(outbase)/f"seed{e['seed']}_N{e['n']}_dt{e['dt']}";out.mkdir(parents=True,exist_ok=True)
 origrows=original['rows']; rows=[];events=dict(original['events']);transitions=[]
 # Fixed original forecasts retained (including abstentions), and no diagnostic reset.
 seenpos={k:any(r[k]>MARGIN for r in origrows) for k in EVENTS}
 dt=e['dt']/2;pilot.DT=dt
 initial_t=t;start=time.monotonic();steps=0;maxtail=g.tail(y[0]);reason='target'
 E_start=g.energy(u)[0];loss=0.;lastZ=g.energy(u)[1]
 def observe():
  row=dict(t=t,n=g.n,dt=dt,**pilot.event(g,y,t,nu))
  E,Z,A2=g.energy(y[0]);row.update(E=E,Z=Z,A2=A2,energy_loss_since_resume=loss,energy_residual_since_resume=E-E_start+loss)
  prev=rows[-1] if rows else origrows[-1]
  for k in EVENTS:
   if k not in events and seenpos[k] and prev[k]>0 and row[k]<0:
    # Accepted samples only; no false precision from interpolation across adaptive changes.
    ev=dict(key=k,bracket=[prev['t'],t],signs=[prev[k],row[k]],reason='actual accepted signed samples')
    events[k]=ev; print('EVENT',json.dumps(dict(seed=e['seed'],lane_n=e['n'],lane_dt=e['dt'],**ev)),flush=True)
   seenpos[k]=seenpos[k] or row[k]>MARGIN
  if not rows or abs(rows[-1]['t']-t)>1e-12:rows.append(row)
  else:rows[-1]=row
  return row
 row=observe();print('RESUME_VERIFIED',json.dumps(dict(lineage=e,initial_observation=row)),flush=True)
 nxt={24:32,32:48,48:64,64:80,80:96}
 def refine(why):
  nonlocal g,y
  n=nxt.get(g.n)
  if n is None or n>maxn:return False
  old=observe(); oldg=g;h=m.Grid(n,workers);un=m.embed(y[0],g,h)
  assert abs(h.energy(un)[0]-g.energy(y[0])[0])<1e-11
  tr=dict(t=t,from_n=g.n,to_n=n,oldtail=g.tail(y[0]),newtail=h.tail(un),why=why,source_field_sha=sha(y[0].tobytes()),embedded_field_sha=sha(un.tobytes()),x_sha=sha(y[1].tobytes()),physical_before={k:old[k] for k in EVENTS})
  g=h;y=(un,y[1],np.zeros_like(un),np.zeros_like(y[1]))
  row=observe();tr['physical_after']={k:row[k] for k in EVENTS};transitions.append(tr);print('REFINE',json.dumps(tr),flush=True)
  return True
 obs=.002
 nextobs=(math.floor(t/obs+1e-8)+1)*obs
 while t<target-1e-12:
  if time.monotonic()-start>seconds:reason='wall_budget';break
  if g.tail(y[0])>=m.PRE:
   if not refine('accepted-stage prethreshold'):reason='spectral_capacity_prethreshold';break
  h=min(dt,target-t,nextobs-t)
  if h<1e-13:nextobs+=obs;continue
  try:yn,ta=pilot.step(g,y,h,nu,False)
  except ValueError as err:
   if str(err)=='CFL':
    dt/=2;pilot.DT=dt;transitions.append(dict(t=t,dt=dt,why='rejected CFL'));print('DT_HALVE',json.dumps(transitions[-1]),flush=True);continue
   if not refine('rejected trial not accepted'):reason='spectral_capacity_rejected';break
   continue
  Znew=g.energy(yn[0])[1]
  loss+=nu*h*(lastZ+Znew)/2 # segment-only trapezoid, NOT exact energy quadrature
  lastZ=Znew
  y=yn;t+=h;steps+=1;maxtail=max(maxtail,ta)
  if abs(t-nextobs)<1e-11 or t>=target-1e-12:
   if abs(t-nextobs)<1e-11:t=nextobs
   row=observe()
   if round(t/obs)%10==0:print('TRACE',json.dumps(dict(seed=e['seed'],lane_n=e['n'],lane_dt=e['dt'],**row)),flush=True)
   nextobs+=obs
 final=observe()
 summary=dict(seed=e['seed'],lane_n=e['n'],lane_dt=e['dt'],initial=original['initial'],early=original['early'],original_reason=original['reason'],original_accepted=original['accepted'],original_rows=origrows,rows=rows,events=events,reason=reason,accepted=t,n=g.n,dt=dt,steps=steps,max_tail=maxtail,transitions=transitions,lineage=e,field_sha=sha(y[0].tobytes()),x_sha=sha(y[1].tobytes()),status={k:('event sampled' if k in events else ('no event through accepted samples' if seenpos[k] else 'no positive phase sampled')) for k in EVENTS})
 (out/'summary.json').write_text(json.dumps(summary,indent=2));np.savez_compressed(out/'last.npz',u=y[0],x=y[1],t=t,nu=nu,dt=dt)
 print('DONE',json.dumps({k:v for k,v in summary.items() if k not in ('original_rows','rows','transitions') }|{'final':final}),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--seed',type=int,required=True);p.add_argument('--root',required=True);p.add_argument('--lineage',required=True);p.add_argument('--out',required=True);p.add_argument('--workers',type=int,default=2);p.add_argument('--maxn',type=int,default=80);p.add_argument('--target',type=float,default=.4);p.add_argument('--seconds',type=int,default=900);a=p.parse_args()
 es=json.loads(Path(a.lineage).read_text());es=[e for e in es if e['seed']==a.seed]
 assert len(es)==3
 for e in sorted(es,key=lambda e:(e['n'],e['dt'])):run(e,Path(a.root),a.out,a.workers,a.maxn,a.target,a.seconds)
