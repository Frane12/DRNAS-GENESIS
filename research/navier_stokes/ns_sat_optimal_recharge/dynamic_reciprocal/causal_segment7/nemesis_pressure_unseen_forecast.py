"""Predeclared unseen-seed test. No fitting to previously simulated original seed.
Seed abc=(-1,-1,-1,-1),h=-1, nu=1/27375, pair x=(0,pi/2,0), y=0.
Event: first sign reversal positive to negative of full physical Gamma' (not native).
Initial-only forecast from exact rational Gamma', Gamma'':
T0=-Gamma'(0)/Gamma''(0) if positive slope-down; otherwise no finite forward
prediction. Early forecast at t=.04 from secant over [.02,.04], no tuning.
No claimed absence of event from a null prediction. Stop at prethreshold.
"""
import argparse,json,math,hashlib
from pathlib import Path
import numpy as np
import nemesis_pressure_history_continuation as m
import nemesis_pressure_event_tangent as pilot
from anisotropic_pressure_gradient_core import getrow, portable,F
ABC=(-1,-1,-1,-1);HEL=-1;NU=1/27375
X=(0,1,0);Y=(0,0,0)
def predict(t,f,df):
 return t-f/df if f>0 and df<0 else None
def run(a):
 m.ABC=ABC;m.HEL=HEL;m.NU=NU;m.XINIT=np.array([X,Y],float)*np.pi/2
 g=m.Grid(a.n,a.workers);u=m.initial(g);x=m.XINIT.copy()
 y=(u,x,np.zeros_like(u),np.zeros_like(x));pilot.DT=a.dt
 out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
 ex=getrow(ABC,HEL,F(1,27375),X,Y)
 assert 'Gamma_second' in ex, 'predeclared strict CORE seed not valid'
 r=m.diag(g,u,x,0.,0.,g.energy(u)[0],a.dt,True)
 for k,k2 in [('H','H'),('Gamma','Gamma'),('grad_rate','Gamma_prime'),('Gamma_second','Gamma_second')]:
  assert abs(r[k]-float(ex[k2]))<1e-8*max(1.,abs(float(ex[k2]))),(k,r[k],ex[k2])
 forecast0=dict(t=0.,f=float(ex['Gamma_prime']),df=float(ex['Gamma_second']),T=predict(0.,float(ex['Gamma_prime']),float(ex['Gamma_second'])),rule='initial exact rational Newton, only f>0 df<0')
 (out/'initial_prediction.json').write_text(json.dumps(dict(seed=portable(ex),forecast=forecast0),indent=2))
 print('PREDICTION_INITIAL',json.dumps(forecast0),flush=True)
 t=0.;rows=[dict(t=0.,**pilot.event(g,y,t,NU))];events=[];lasty=y;lastt=0.;max_tail=0.;reason='target';forecastearly=None
 while t<a.T-1e-12:
  goal=min(a.T,(round(t/.002)+1)*.002)
  try:
   while t<goal-1e-12:
    if g.tail(y[0])>=m.PRE:raise ValueError('spectral capacity prethreshold')
    h=min(a.dt,goal-t);yn,ta=pilot.step(g,y,h,NU,False)
    max_tail=max(max_tail,ta);y=yn;t+=h
   t=goal
  except ValueError as ex:reason=str(ex);break
  cur=pilot.event(g,y,t,NU);row=dict(t=t,**cur);prev=rows[-1];rows.append(row)
  if round(t/.002)%10==0:print('TRACE',json.dumps(row),flush=True)
  if abs(t-.04)<1e-10:
   first=next(v for v in rows if abs(v['t']-.02)<1e-10)
   f=cur['grad_rate'];df=(f-first['grad_rate'])/.02
   forecastearly=dict(t=t,f=f,df=df,T=predict(t,f,df),rule='fixed [.02,.04] secant, only f>0 df<0',valid_holdout=not events)
   (out/'early_prediction.json').write_text(json.dumps(forecastearly,indent=2));print('PREDICTION_EARLY',json.dumps(forecastearly),flush=True)
  if not events and prev['grad_rate']>0 and cur['grad_rate']<0:
   ev=pilot.root(g,lasty,y,lastt,t,prev,cur,'grad_rate',NU,False);events.append(ev);print('EVENT',json.dumps(ev),flush=True)
  lasty=y;lastt=t
 summary=dict(n=a.n,dt=a.dt,nu=NU,reason=reason,accepted=t,max_tail=max_tail,forecast0=forecast0,forecastearly=forecastearly,events=events,rows=rows,field_sha=hashlib.sha256(y[0].tobytes()).hexdigest())
 (out/'summary.json').write_text(json.dumps(summary,indent=2));np.savez_compressed(out/'last.npz',u=y[0],x=y[1],t=t,nu=NU)
 print('DONE',json.dumps({k:v for k,v in summary.items() if k!='rows'}),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--n',type=int,required=True);p.add_argument('--dt',type=float,required=True);p.add_argument('--T',type=float,default=.3);p.add_argument('--workers',type=int,default=2);p.add_argument('--out',required=True);run(p.parse_args())
