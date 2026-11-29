import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np, json,csv,argparse,time
from pathlib import Path
from rc4 import model, intervals, sky, audit
OUT=Path(__file__).parent
L,contrib,_=model(.2,24); _,_,fine=model(.05,48)
A=list(range(30,91,10)); M=['mean','tail','adaptive','standard']; penalty=.25

def task(r):
 t=int(r.choice([5,10,20,25])); obj=str(r.choice(['mean','tail'])); depth=r.uniform(.5,2.1); spread=r.choice([.12,.65]); shift=r.choice([.12,.65]); h=r.uniform(.12,.8); sol=r.uniform(.5,5)
 def sample(n):return [sky(float(np.clip(r.normal(depth,spread),.25,3)),r.uniform(-shift,shift),h*r.uniform(.75,1.25),sol*r.uniform(.7,1.3)) for _ in range(n)]
 return t,obj,[t/10,depth,spread,shift,h,sol/5],sample(8),sample(12)
def score(v,obj):
 v=np.asarray(v);return float(v.mean() if obj=='mean' else np.sort(v)[:int(np.ceil(len(v)/4))].mean())
def candidates(task,methods=M):
 t,obj,x,D,_=task; data={}; result={}
 for a in A:
  z=[contrib(t+273.15,a,s) for s in D];data[a]=(np.array([b for b,v in z]),np.array([v for b,v in z]))
 def opt(w):
  best=(-np.inf,None)
  for a,(b,v) in data.items():
   for k,(val,idx) in enumerate(intervals(w@v,3,2)):
    u=w@b+val-penalty*k
    if u>best[0]:best=(u,(a,[(round(3+.2*i,6),round(3+.2*j,6)) for i,j in idx]))
  return best[1]
 def vals(d):
  a,bs=d;b,v=data[a];mask=np.zeros(len(L),bool)
  for lo,hi in bs:mask|=(L>=lo)&(L<hi)
  return b+v[:,mask].sum(axis=1)
 def utility(d):return score(vals(d),obj)-penalty*len(d[1])
 def weights(d,mix=0):
  q=np.argsort(vals(d))[:2];w=np.full(8,mix/8);w[q]+=(1-mix)/2;return w
 base=(90,[(8,13)])
 if 'standard' in methods:result['standard']=(base,0)
 if 'mean' in methods or 'adaptive' in methods:m=opt(np.ones(8)/8);result['mean']=(m,7)
 if 'tail' in methods or 'adaptive' in methods:n=opt(weights(base));result['tail']=(n,7)
 if 'adaptive' in methods:
  current=max([m,n],key=utility); seen=[m,n]; rounds=0
  for _ in range(3):
   nxt=opt(weights(current,.05));rounds+=1
   if nxt in seen or utility(nxt)<=utility(current)+1e-9:break
   seen.append(nxt);current=nxt
  result['adaptive']=(current,7*(2+rounds))
 return {k:v for k,v in result.items() if k in methods}
def evaluate(task,d):
 t,obj,x,D,H=task;v=[fine(t+273.15,d,s) for s in H];s=score(v,obj);return s-penalty*len(d[1]),s,int(sum(p>0 for p in v))
def choose(task,mem):
 t,obj,x,D,H=task;pool=[r for r in mem if r['objective']==obj]; near=sorted(pool,key=lambda r:np.linalg.norm(np.array(x)-r['features']))[:9]
 return max(M,key=lambda m:np.mean([r['methods'][m]['utility']-max(v['utility'] for v in r['methods'].values())-.015*r['methods'][m]['calls'] for r in near]))
def main():
 p=argparse.ArgumentParser();p.add_argument('--train',action='store_true');p.add_argument('--test',action='store_true');a=p.parse_args();start=time.perf_counter()
 if a.train:
  r=np.random.default_rng(51021);mem=[]
  for i in range(48):
   t=task(r);ms={}
   for m,(d,c) in candidates(t).items():
    u,s,n=evaluate(t,d);ms[m]=dict(utility=u,score=s,positive=n,calls=c,design=d)
   mem.append(dict(id=i,objective=t[1],features=t[2],methods=ms))
  (OUT/'memory.json').write_text(json.dumps(mem,indent=2));print('trained',len(mem))
 if a.test:
  mem=json.loads((OUT/'memory.json').read_text());r=np.random.default_rng(81736);rows=[]
  fixed=max(M,key=lambda m:np.mean([q['methods'][m]['utility']-.015*q['methods'][m]['calls'] for q in mem]))
  for i in range(60):
   t=task(r);chosen=choose(t,mem); ds=candidates(t);v={m:(*evaluate(t,d),c,d) for m,(d,c) in ds.items()};oracle=max(M,key=lambda m:v[m][0])
   for arm,m in [('memory',chosen),('fixed_train',fixed),('mean','mean'),('tail','tail'),('adaptive','adaptive'),('standard','standard'),('oracle',oracle)]:
    u,s,n,c,d=v[m];rows.append(dict(id=i,objective=t[1],target=t[0],features=json.dumps(t[2]),arm=arm,method=m,utility=u,power=s,positive=n,calls=c,angle=d[0],bands=json.dumps(d[1])))
  with (OUT/'holdout.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
  summary={}
  for arm in ['memory','fixed_train','mean','tail','adaptive','standard','oracle']:
   rr=[q for q in rows if q['arm']==arm];summary[arm]=dict(utility=float(np.mean([q['utility'] for q in rr])),power=float(np.mean([q['power'] for q in rr])),calls=float(np.mean([q['calls'] for q in rr])),positive=sum(q['positive'] for q in rr),methods={m:sum(q['method']==m for q in rr) for m in M})
  paired={}
  for arm in summary:
   if arm=='memory':continue
   d=np.array([q['utility'] for q in rows if q['arm']=='memory'])-np.array([q['utility'] for q in rows if q['arm']==arm]);paired[arm]=dict(mean=float(d.mean()),wins=int(sum(d>1e-8)),ties=int(sum(abs(d)<=1e-8)),losses=int(sum(d< -1e-8)))
  res=dict(train=len(mem),test=60,scenarios_per_task=12,dp_checks=audit(),fixed=fixed,summary=summary,paired=paired,elapsed_s=time.perf_counter()-start);(OUT/'results.json').write_text(json.dumps(res,indent=2));print(json.dumps(res,indent=2))
if __name__=='__main__':main()
