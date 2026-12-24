from dns import *

def episodes(rows):
 states=[];state=None
 for r in rows:
  new=1 if r['Q']>1.01 else -1 if r['Q']<.99 else 0
  if new and new!=state:states.append((r['t'],r['Q'],r['H'],new));state=new
 return states

rng=np.random.default_rng(20261224)
for i in range(12):
 x=np.array(X,dtype=int)
 if i<6:
  # bounded nontrivial perturbation of full rank3 field1; all six modes stay active
  x += rng.integers(-2,3,len(x))*1000
 else:
  x=rng.integers(-4,5,len(x))*1000
 for j in range(len(KS)):
  if not np.any(x[4*j:4*j+4]):x[4*j]=1000
 temp=DNS(20,.5,KS,x.tolist());_,_,d0=temp.eval(temp.u,True)
 # adjust viscosity by rms amplitude, keeping comparable effective Reynolds number
 nu=(.35,.45,.55)[i%3]*np.sqrt(d0['E']/221)
 rows,status=DNS(20,nu,KS,x.tolist()).run(.2,.001,tail_gate=.002)
 ep=episodes(rows)
 posnegpos=any(a[-1]==1 and b[-1]==-1 and c[-1]==1 for a,b,c in zip(ep,ep[1:],ep[2:]))
 print(json.dumps(dict(id=i,x=x.tolist(),nu=nu,N=20,dt=.001,T=.2,status=status,summary=summarize(rows,status),episodes=ep,posnegpos=posnegpos),separators=(',',':')),flush=True)
