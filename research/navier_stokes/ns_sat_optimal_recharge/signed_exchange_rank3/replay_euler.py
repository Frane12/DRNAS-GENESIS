import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'euler_control'))
from euler_control import Euler
from signed_exchange import data,reduce
import json

sim=Euler(48);u=sim.u.copy();dt=.00025;Mp=221*966
for step in range(1,201):
 u,delta=sim.step(u,dt)
 _,_,d=sim.eval(u,True);t=step*dt;Mp=max(Mp,d['EZ'])
 assert d['Atail']<=1e-4 and d['div']<1e-10 and abs(d['E']-221)/221<1e-7
 if step in [120,200]:
  full=sim.full_diag(u);assert full['B_out_retained']<=1e-4
  for M in [96,128]:
   r=reduce(data(u,M),0.,Mp,'Euler_replay_N48',t)
   r['record_basis']='dense observed accepted RK4-step maximum, not certified continuum supremum';r['replay_dt']=dt;r['Atail']=d['Atail'];r['B_out']=full['B_out_retained']
   print(json.dumps(r,separators=(',',':')),flush=True)
