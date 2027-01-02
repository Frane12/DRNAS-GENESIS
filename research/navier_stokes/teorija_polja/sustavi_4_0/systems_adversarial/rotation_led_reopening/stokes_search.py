import numpy as np,json
from scipy.stats import qmc
nu=.1
times=np.arange(0,2.001,.025)
# Fixed search design: 256 seeds × 8 centers. This is adversarial selection, not blind forecast.
r=qmc.Sobol(3,scramble=True,seed=1009).random_base2(8)*.6-.3
centers=qmc.Sobol(3,scramble=True,seed=88).random_base2(3)*2*np.pi
points=r[None,:,:]+centers[:,None,:]
modes=np.array([(1,0,0),(0,1,1),(1,1,0),(1,0,1),(2,1,-1),(1,-2,2),(3,1,0),(1,3,-1),(2,-2,1),(3,2,1),(2,0,3),(1,-3,2)])
k2=np.sum(modes*modes,axis=1)
decay=np.exp(-nu*times[:,None]*k2)
dot=points@modes.T
def calc(seed):
 rng=np.random.default_rng(seed)
 c=rng.normal(size=(len(modes),3));c-=np.sum(c*modes,axis=1)[:,None]*modes/k2[:,None];c/=np.linalg.norm(c,axis=1)[:,None]
 c*=rng.uniform(.4,1.6,len(modes))[:,None]
 ph=rng.uniform(0,2*np.pi,len(modes))
 w=np.einsum('tm,prm,mk->tprk',decay,np.cos(dot+ph),c,optimize=True)
 a=np.einsum('tm,prm,mk->tprk',-nu*k2*decay,np.cos(dot+ph),c,optimize=True)
 ap=w*(np.sum(w*a,axis=-1)/np.maximum(1e-30,np.sum(w*w,axis=-1)))[...,None]
 M=lambda w,a:np.einsum('tpri,tprj->tpij',w,a,optimize=True)/len(r)
 B=M(w,a); B=(B+B.swapaxes(-1,-2))/2
 I=M(w,ap);I=(I+I.swapaxes(-1,-2))/2
 vals,Q=np.linalg.eigh(B[0]);Q=Q[:,:,:2]
 Pr=lambda A:np.einsum('pij,tpik,pkl->tpjl',Q,A,Q,optimize=True)
 b=np.linalg.eigvalsh(Pr(B));i=np.linalg.eigvalsh(Pr(I));o=np.linalg.eigvalsh(Pr(B-I))
 best=None
 for p in range(len(centers)):
  if b[0,p,0]>-.005 or vals[p,2]-vals[p,1]<.005:continue
  # First sustained onset on locked weak plane. Observe true event crossing from negative and intensity ND.
  for j in range(1,len(times)-2):
   if np.min(b[j:j+3,p,0])>.005:
    if np.max(i[j-1:j+3,p,1])<-.002 and np.min(o[j-1:j+3,p,0])>.005 and np.trace(I[j,p])<-.005:
     score=min(np.min(b[j:j+3,p,0]),-np.max(i[j-1:j+3,p,1]))
     if best is None or score>best['score']:best=dict(seed=seed,p=p,t=float(times[j]),score=float(score),modes=modes.tolist(),c=c.tolist(),ph=ph.tolist(),center=centers[p].tolist(),B=b[j-1:j+3,p].tolist(),I=i[j-1:j+3,p].tolist(),O=o[j-1:j+3,p].tolist(),traceI=float(np.trace(I[j,p])))
    break
 return best
best=None; results=[]
for seed in range(256):
 x=calc(seed)
 if x:
  results.append(x)
  if best is None or x['score']>best['score']:best=x;print('CANDIDATE',seed,x['p'],x['t'],x['score'],flush=True)
 if seed%32==31: print('searched',seed+1,'hits',len(results),flush=True);json.dump(dict(best=best,results=results,checked=seed+1),open('search.json','w'))
print('DONE',best,flush=True)
