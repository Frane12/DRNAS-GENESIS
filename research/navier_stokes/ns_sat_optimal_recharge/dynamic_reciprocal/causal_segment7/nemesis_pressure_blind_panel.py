"""Frozen four-seed external holdout. Periodic 3D full Galerkin trajectories.
No historical event traces inspected for selection; four deterministic variants.
Physical Gamma' and global H: first + to - crossing (Scrit' likewise, not refill).
Exact rational initial jets for Gamma',H; early [.02,.04] secant for all.
Same threshold and horizon across seeds; no post-outcome model tuning.
"""
import argparse,json,math,hashlib
from pathlib import Path
import numpy as np
import nemesis_pressure_history_continuation as m
import nemesis_pressure_event_tangent as pilot
import anisotropic_pressure_gradient_core as c
F=c.F
# (abc,h,a,nu, phase quarter turns, helical curl admixture, pair quarter positions)
# Phase applied to a single canonical active Fourier pair; helicity is varied by
# rational +/- curl admixture, not asserted to be pure helical polarization.
PANEL=[
 ((-1,0,1,-1),1,F(1),F(1,100),1,F(1,4),(1,0,1),(0,0,0)),
 ((1,1,-1,0),-1,F(1,2),F(1,500),2,F(-1,4),(0,1,1),(0,0,0)),
 ((0,1,1,1),2,F(3,2),F(1,50),3,F(1,3),(1,1,0),(0,0,0)),
 ((1,-1,0,-1),-2,F(3,4),F(1,1000),1,F(-1,3),(1,0,0),(0,0,0))]
EVENTS=('grad_rate','H','crit_rate')
MARGIN=1e-8
HORIZON=.2

def make_seed(i):
 abc,h,a,nu,qq,hel,X,Y=PANEL[i]
 u=c.shape(abc,h)[0]
 canon=sorted(k for k in u if k>tuple(-v for v in k))
 k=canon[i%len(canon)];kn=tuple(-v for v in k)
 ph=c.phase(1,qq)
 u[k]=tuple(c.mul(v,ph) for v in u[k]);u[kn]=tuple((v[0],-v[1]) for v in u[k])
 for k,v in list(u.items()):
  curl=tuple(c.mul(c.I,c.add(c.scl(v[(j+2)%3],k[(j+1)%3]),c.scl(v[(j+1)%3],-k[(j+2)%3]))) for j in range(3))
  u[k]=tuple(c.scl(c.add(v[j],c.scl(curl[j],hel)),a) for j in range(3))
 assert all(c.dotk(k,v)==c.Z and u[tuple(-x for x in k)]==tuple((z[0],-z[1]) for z in v) for k,v in u.items())
 N=c.conv(u);p=c.pressure(u); P=sum(sum(j*j for j in k)*c.normdot(v,N.get(k,(c.Z,)*3)) for k,v in u.items()); A2=sum(sum(j*j for j in k)**2*c.normdot(v,v) for k,v in u.items())
 c.CACHE.clear()
 ex=c.row(abc,h,P,A2,nu,X,Y,c.material_endpoint(u,p,X,nu),c.material_endpoint(u,p,Y,nu))
 ex=c.second(u,N,p,nu,X,Y,ex)
 # True measured initial total helicity, not label h.
 helicity=sum(c.normdot(v,tuple(c.mul(c.I,c.add(c.scl(v[(j+2)%3],k[(j+1)%3]),c.scl(v[(j+1)%3],-k[(j+2)%3]))) for j in range(3))) for k,v in u.items())
 spec=dict(seed=i,abc=abc,h=h,amplitude=a,nu=nu,phase_quarters=qq,curl_admixture=hel,pair_X=X,pair_Y=Y,helicity=helicity)
 return u,ex,spec

def forecast(t,f,df):
 if not math.isfinite(f) or not math.isfinite(df):return dict(T=None,why='nonfinite')
 if f<=MARGIN:return dict(T=None,why='no positive phase at forecast')
 if df>=-MARGIN*max(1.,abs(f)):return dict(T=None,why='no sufficiently negative slope')
 tp=t-f/df
 return dict(T=tp,why='within horizon' if tp<=HORIZON else 'outside preregistered horizon')

def run(i,n,dt,workers,outbase):
 coeff,ex,spec=make_seed(i);nu=float(PANEL[i][3]);m.NU=nu;pilot.DT=dt
 g=m.Grid(n,workers);u=np.zeros((3,n,n,n),complex)
 for k,v in coeff.items():u[(slice(None),)+tuple(j%n for j in k)]=[complex(float(a),float(b)) for a,b in v]
 x=np.array([PANEL[i][-2],PANEL[i][-1]],float)*np.pi/2
 y=(u,x,np.zeros_like(u),np.zeros_like(x));t=0.
 out=Path(outbase)/f'N{n}_dt{dt}';out.mkdir(parents=True,exist_ok=True)
 row=m.diag(g,u,x,0.,0.,g.energy(u)[0],dt,True)
 for k,k2 in [('H','H'),('Hprime','Hprime'),('Gamma','Gamma'),('grad_rate','Gamma_prime'),('Gamma_second','Gamma_second')]:
  assert abs(row[k]-float(ex[k2]))<1e-8*max(1.,abs(float(ex[k2]))),(k,row[k],ex[k2])
 initial={}
 for k,f,df in [('grad_rate',ex['Gamma_prime'],ex['Gamma_second']),('H',ex['H'],ex['Hprime'])]:
  initial[k]=dict(t=0.,f=str(f),df=str(df),**forecast(0.,float(f),float(df)))
 initial['crit_rate']=dict(T=None,why='initial slope not exact rational; use predeclared early secant')
 (out/'initial.json').write_text(json.dumps(dict(spec=c.portable(spec),exact=c.portable(ex),forecast=initial),indent=2))
 print('PREDICTION_INITIAL',json.dumps(dict(spec=c.portable(spec),n=n,dt=dt,initial=initial)),flush=True)
 start=pilot.event(g,y,t,nu);rows=[dict(t=0.,**start)];seenpos={k:start[k]>MARGIN for k in EVENTS}
 prior=y;priort=0.;events={};earlies={};max_tail=0.;reason='target'
 while t<HORIZON-1e-12:
  goal=min(HORIZON,(round(t/.002)+1)*.002)
  try:
   while t<goal-1e-12:
    if g.tail(y[0])>=m.PRE:raise ValueError('spectral capacity prethreshold')
    h=min(dt,goal-t);yn,ta=pilot.step(g,y,h,nu,False)
    max_tail=max(max_tail,ta);y=yn;t+=h
   t=goal
  except ValueError as err:reason=str(err);break
  cur=pilot.event(g,y,t,nu);prev=rows[-1];rows.append(dict(t=t,**cur))
  for k in EVENTS:
   if k not in events and seenpos[k] and prev[k]>0 and cur[k]<0:
    ev=pilot.root(g,prior,y,priort,t,prev,cur,k,nu,False);events[k]=ev;print('EVENT',json.dumps(dict(seed=i,n=n,dt=dt,**ev)),flush=True)
   seenpos[k]=seenpos[k] or cur[k]>MARGIN
  if abs(t-.04)<1e-10:
   first=next(v for v in rows if abs(v['t']-.02)<1e-10)
   for k in EVENTS:
    df=(cur[k]-first[k])/.02
    earlies[k]=dict(t=t,f=cur[k],df=df,valid_holdout=k not in events,**forecast(t,cur[k],df))
   (out/'early.json').write_text(json.dumps(earlies,indent=2));print('PREDICTION_EARLY',json.dumps(dict(seed=i,n=n,dt=dt,early=earlies)),flush=True)
  prior=y;priort=t
 status={k:('event sampled' if k in events else ('no event through accepted time' if seenpos[k] else 'no positive phase sampled')) for k in EVENTS}
 summary=dict(seed=i,spec=c.portable(spec),n=n,dt=dt,reason=reason,accepted=t,max_tail=max_tail,initial=initial,early=earlies,events=events,status=status,rows=rows,field_sha=hashlib.sha256(y[0].tobytes()).hexdigest())
 (out/'summary.json').write_text(json.dumps(summary,indent=2));np.savez_compressed(out/'last.npz',u=y[0],x=y[1],t=t,nu=nu)
 print('DONE',json.dumps({k:v for k,v in summary.items() if k!='rows'}),flush=True)

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--seed',type=int,required=True,choices=range(4));p.add_argument('--out',required=True);p.add_argument('--workers',type=int,default=2)
 a=p.parse_args()
 # Controls run sequentially within each seed lane, no massive jobs.
 for n,dt in [(24,.001),(32,.001),(32,.0005)]:
  run(a.seed,n,dt,a.workers,a.out)
