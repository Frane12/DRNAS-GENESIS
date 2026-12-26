from dns import *

def episodes(rows):
 states=[];state=None
 for r in rows:
  new=1 if r['Q']>1.01 else -1 if r['Q']<.99 else 0
  if new and new!=state:states.append((r['t'],r['Q'],r['H'],new));state=new
 return states

for nu in [.45,.5]:
 rows,status=DNS(48,nu).run(.2,.001,tail_gate=.002)
 print(json.dumps(dict(nu=nu,N=48,dt=.001,T=.2,status=status,summary=summarize(rows,status),episodes=episodes(rows),rows=rows),separators=(',',':')),flush=True)
