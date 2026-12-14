"""Segmented rational residual and signed reference source; WINDOW25 frozen algebra. T3 only."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
PARENT=HERE if (HERE/"check25.py").is_file() else HERE.parent/"RAW-NONRESONANT-WINDOW25"
sys.path.insert(0,str(PARENT))
from check25 import *
from collections import defaultdict
from statistics import median
import hashlib
M=32

def down(x):
 x=F(x);return F(x.numerator*D//x.denominator,D)
@lru_cache(None)
def exint(x):
 assert x>=0
 y=x;n=0
 while y>F(1,2):y/=2;n+=1
 t=s=F(1)
 for i in range(1,20):t*=-y/i;s+=t
 lo=down(s);hi=up(s-t*y/20)
 for _ in range(n):lo=down(lo*lo);hi=up(hi*hi)
 return max(F(0),lo),min(F(1),hi)
@lru_cache(None)
def lavg(r,s,nu,t):
 # L(t)/t is decreasing, extended by 1 at zero.
 assert 0<r<=s and nu>0 and t>=0
 if t==0:return F(1),F(1)
 a,b=exint(nu*r*t);c0,d0=exint(nu*s*t)
 if r==s:return a,b
 z=nu*(s-r)*t
 return max(F(0),down((a-d0)/z)),min(F(1),up((b-c0)/z))
@lru_cache(None)
def sigint(sig,nu,l,h):
 a,b=exint(nu*sum(sig[0])*h)[0],exint(nu*sum(sig[0])*l)[1]
 for r,s in sig[1]:
  a=down(a*l*lavg(r,s,nu,h)[0]);b=up(b*h*lavg(r,s,nu,l)[1])
 return a,b

def coeffnorms(f,p,modal=False):
 groups=defaultdict(F)
 for (sig,q),v in f.items():groups[(sig,q) if modal else sig]+=q2(q)**p*dot(v,v)
 out=defaultdict(F)
 for key,z in groups.items():out[key[0] if modal else key]+=rt(z)
 return out

def weightedpair(a,b,K,soft,rate=None):
 by=defaultdict(list)
 for (s,q),v in b.items():by[q].append((s,v))
 out=defaultdict(F)
 for (s,q),v in a.items():
  V=weight(q,K,soft)[1]
  if rate is not None: V*=rate(q)
  for t,w in by[q]:out[comb(s,t)]+=V*dot(v,w)
 return {s:x for s,x in out.items() if x}

def addsc(a,b):
 c=defaultdict(F,a)
 for s,x in b.items():c[s]+=x
 return {s:x for s,x in c.items() if x}

def bounds(co,iv):
 low=high=F(0)
 for s,x in co.items():
  l,h=iv[s]
  if x>=0:low+=x*l;high+=x*h
  else:low+=x*h;high+=x*l
 return down(low),up(high)

def ns_trial(geo,A,h,K,nu,old):
 T=1/(nu*K*K);a=initial(geo,A,h,K);n=conv(a,a);b=picard(a,n);v={**a,**b};f={key:mul(-1,x) for key,x in conv(v,v).items() if key[0][1]};verify(f)
 cs=[coeffnorms(f,0),coeffnorms(f,1),coeffnorms(v,1,True),coeffnorms(v,2,True)]
 pairs=[];lam=d*nu*K*K
 for soft in (False,True):
  Z={s:x/2 for s,x in weightedpair(v,v,K,soft).items()}
  P=addsc(weightedpair(v,v,K,soft,lambda q:lam/2-nu*q2(q)),weightedpair(v,n,K,soft))
  pairs.append((Z,P))
 sigs=set().union(*(set(x) for x in cs),*(set(x) for p in pairs for x in p))
 e0=e1=F(0);action=[F(0),F(0)];positive=[0,0];negative=[0,0]
 for j in range(M):
  l,h0=T*j/M,T*(j+1)/M;dt=h0-l;iv={s:sigint(s,nu,l,h0) for s in sigs}
  I0,I1,G,H=[up(dt*sum(x*iv[s][1] for s,x in co.items())) for co in cs]
  e0=up((e0+I0)*expup(G));e1=up((e1+I1+H*e0)*expup(2*G))
  for z,(Z,P) in enumerate(pairs):
   zu=bounds(Z,iv)[1];pu=bounds(P,iv)[1]
   if zu>0 and pu>0:action[z]+=dt*pu;positive[z]+=1
   else:negative[z]+=1
 al=mode_amplitudes(a,nu,T);bl=mode_amplitudes(b,nu,T);amps={q:al.get(q,0)+bl.get(q,0) for q in set(al)|set(bl)}
 out=[]
 for z,soft in enumerate((False,True)):
  o=old[z];B0=F(o['B0']);av_old=F(o['Av']);assert B0>0
  E0=min(e0,F(o['E0']));E1=min(e1,F(o['E1']));boot=8*E1<nu
  BU=rt(sum(weight(q,K,soft)[0]*x*x for q,x in amps.items()));VU=rt(sum(abs(weight(q,K,soft)[1])*x*x for q,x in amps.items()));CU=1 if soft else 4
  EU=min(E0,rt(CU)*E1/K);Habs=min(rt(c)*EU,rt(max(c/4,rho*CU))*E1/K)
  delta=min(c*(BU*EU+EU*EU/2),VU*Habs+Habs*Habs/2)
  Anew=up(action[z]/B0);S=min(up(min(av_old,Anew)+2*delta/B0),F(o['S']))
  out.append(dict(geo=geo,A=str(A),h=str(h),K=K,nu=str(nu),T=str(T),soft=soft,E0=str(E0),E1=str(E1),seg_E0=str(e0),seg_E1=str(e1),old_E0=o['E0'],old_E1=o['E1'],old_Av=o['Av'],signed_Av=str(Anew),old_S=o['S'],S=str(S),old_boot=o['boot'],boot=boot,old_pass=o['passed'],passed=boot and S<threshold,positive_cells=positive[z],nonpositive_cells=negative[z],source_signatures=len(pairs[z][1]),res_modes=len({q for _,q in f})))
 return out

def main():
 import argparse
 ap=argparse.ArgumentParser();ap.add_argument('--segments',type=int,default=32);args=ap.parse_args();global M;M=args.segments;assert M>0
 assert hashlib.sha256((PARENT/'check25.py').read_bytes()).hexdigest()=='231e0c6a502bd5fe0d37735606a43cbd9423b9548a40b423a80a7710e5520989'
 p=PARENT/'results25.json';assert hashlib.sha256(p.read_bytes()).hexdigest()=='26ce6f827f410d6750b9df0fc3a80e9fe09ec51376aaacba911bdfacb03c20c9'
 old=json.loads(p.read_text())['rows'];index={(r['geo'],F(r['A']),F(r['h']),r['K'],F(r['nu']),r['soft']):r for r in old if r['method']=='picard'}
 rows=[]
 for prm in product((1,2,3),(F(1,100),F(1,10)),(F(1,1000),F(1,20)),(4,8),(F(1,50),F(2,25))):
  rows+=ns_trial(*prm,[index[(*prm,s)] for s in (False,True)])
  print('done',len(rows)//2,flush=True)
 stats=[]
 for g,s in product((1,2,3),(False,True)):
  rr=[x for x in rows if x['geo']==g and x['soft']==s];stats.append(dict(geo=g,soft=s,n=len(rr),old_boot=sum(x['old_boot'] for x in rr),boot=sum(x['boot'] for x in rr),old_pass=sum(x['old_pass'] for x in rr),passed=sum(x['passed'] for x in rr),median_E1_ratio=float(median(F(x['E1'])/F(x['old_E1']) for x in rr)),median_S_ratio=float(median(F(x['S'])/F(x['old_S']) for x in rr))))
 out=dict(segments=M,parameters=len(rows)//2,stats=stats,rows=rows);Path(__file__).with_name(f'results26_{M}.json').write_text(json.dumps(out,indent=2)+'\n');print(stats)
if __name__=='__main__':main()
