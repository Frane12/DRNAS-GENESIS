"""Source-specific directed-triad amplitude/rotation/activation; rational phase pair."""
import sys,json,math
from pathlib import Path
base=Path(__file__).resolve().parent.parent
mixdir=base/'mix_curvature' if (base/'mix_curvature').exists() else base/'mix-curvature'
sys.path.insert(0,str(mixdir))
from core_phase_exact import Q,I,zero,initial,adv,grad_part,scale,add,inner,conj,dot,plus,times,jet
from collections import defaultdict
from itertools import product
def projvec(k,a):
 k2=dot(k,k)
 return plus(a,times(-dot(k,a)/k2,k)) if k2 else a
def tri(k,p,q,a,b,c):return dot(conj(a),projvec(k,times(dot(b,q),c)))
def run(tag,sign):
 u=initial(tag,sign);G=adv(u,u);p=grad_part(G);N=add(p,scale(G,-1));nu=inner(u,N,1)/inner(u,u,2)
 h={'convection':scale(G,-1),'pressure':p,'viscosity':scale(u,-nu,1)}
 v=add(*h.values());pool=sorted(set(u)|set().union(*(set(x) for x in h.values())))
 sums={name:defaultdict(lambda:Q.zero.x) for name in h};T=Q.zero.x; magnitudes=[];active=0;zero_nonzero=0
 for p0,q0 in product(pool,repeat=2):
  k=plus(p0,q0);w=dot(k,k)
  if not w or k not in pool:continue
  uk=u.get(k,zero);up=u.get(p0,zero);uq=u.get(q0,zero);c=tri(k,p0,q0,uk,up,uq)
  T+=2*w*c.y
  if c!=Q.zero:
   a2=c.x*c.x+c.y*c.y
   magnitudes.append((float(2*w*c.y),2*w*math.sqrt(float(a2))))
   active+=1
  for s,src in h.items():
   cd=tri(k,p0,q0,src.get(k,zero),up,uq)+tri(k,p0,q0,uk,src.get(p0,zero),uq)+tri(k,p0,q0,uk,up,src.get(q0,zero))
   rate=2*w*cd.y;sums[s]['total']+=rate
   if c!=Q.zero:
    amp=2*w*c.y*(c.x*cd.x+c.y*cd.y)/a2
    sums[s]['amplitude']+=amp;sums[s]['rotation']+=rate-amp
   elif rate!=0:
    zero_nonzero+=1
    key='new_receiver' if uk==zero else ('new_donor' if up==zero or uq==zero else 'geometric_zero')
    sums[s][key]+=rate
 for s in sums:
  assert sums[s]['total']==sum(sums[s][k] for k in ['amplitude','rotation','new_receiver','new_donor','geometric_zero'])
 assert T==2*inner(u,N,1)
 Pprime=2*(inner(v,N,1)+inner(u,add(grad_part(add(adv(v,u),adv(u,v))),scale(add(adv(v,u),adv(u,v)),-1)),1))
 assert sum(s['total'] for s in sums.values())==Pprime
 assert sums['viscosity']['rotation']==0 and all(sums['viscosity'][x]==0 for x in ['new_receiver','new_donor','geometric_zero'])
 a=sum(x[1] for x in magnitudes);plusT=sum(max(x[0],0) for x in magnitudes);minusT=sum(max(-x[0],0) for x in magnitudes)
 row=jet(tag,sign)[0]
 return dict(tag=tag,sign=sign,nu=str(nu),P=str(T/2),Zpp=str(row['Zpp']),twoPprime=str(Pprime),active_directed=active,zero_activation_terms=zero_nonzero,amplitude=a,phase_use=(plusT+minusT)/a,cancellation=(plusT-minusT)/(plusT+minusT),sources={s:{k:str(z) for k,z in r.items()} for s,r in sums.items()},sources_float={s:{k:float(z) for k,z in r.items()} for s,r in sums.items()})
res=[run(tag,s) for tag in ['PDF','NEMESIS'] for s in [1,-1]]
print(json.dumps(res,indent=2))
