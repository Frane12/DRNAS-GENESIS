from dns import *

def episodes(rows):
 states=[];state=None
 for r in rows:
  new=1 if r['Q']>1.01 else -1 if r['Q']<.99 else 0
  if new and new!=state:states.append((r['t'],r['Q'],r['H'],new));state=new
 return states

# Exact rank3 ABC Beltrami equilibrium plus small six-mode integer-coefficient perturbation.
rng=np.random.default_rng(2026122402)
base=[500,0,0,500,0,-500,500,0,0,0,0,0,500,0,0,500,0,0,0,0,0,0,0,0]
for i in range(8):
 x=np.array(base,dtype=int)
 for mode in [2,4,5]:
  vals=rng.integers(-4,5,4)*(10 if i<4 else 20)
  if not np.any(vals):vals[0]=10
  x[4*mode:4*mode+4]=vals
 nu=[.0005,.001,.002,.004,.001,.002,.004,.008][i]
 rows,status=DNS(20,nu,KS,x.tolist()).run(3.,.01,tail_gate=.002)
 ep=episodes(rows)
 posnegpos=any(a[-1]==1 and b[-1]==-1 and c[-1]==1 for a,b,c in zip(ep,ep[1:],ep[2:]))
 print(json.dumps(dict(id=i,x=x.tolist(),nu=nu,N=20,dt=.01,T=3.,status=status,summary=summarize(rows,status),episodes=ep,posnegpos=posnegpos),separators=(',',':')),flush=True)
