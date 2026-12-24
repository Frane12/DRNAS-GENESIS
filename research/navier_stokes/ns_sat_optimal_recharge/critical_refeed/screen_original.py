from dns import *

def episodes(rows):
 states=[];state=None
 for r in rows:
  new=1 if r['Q']>1.01 else -1 if r['Q']<.99 else 0
  if new and new!=state:states.append((r['t'],r['Q'],r['H'],new));state=new
 return states
for N, nu in [(24, n) for n in [737/11670,.1,.25,.5,1.,2.]]+[(32,n) for n in [.45,.5,.55]]:
 rows,status=DNS(N,nu).run(.15 if N==24 else .18,.001,tail_gate=.002)
 print(json.dumps(dict(nu=nu,N=N,dt=.001,T=.15 if N==24 else .18,status=status,summary=summarize(rows,status),episodes=episodes(rows)),separators=(',',':')),flush=True)
