import json, zipfile, io, random, hashlib, argparse
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from scipy.fft import fftfreq,rfftfreq
p0=lambda x:F(15,16)*(x-F(19,48)*x**3)
p1=lambda x:-1/(3*x)-F(19,24)*x+F(361,2304)*x**3
c0=p0(F(1,2))+p1(F(5,8))-p1(F(1,2))
assert c0==F(2804057,5898240)
def c(x):
 if x>=F(5,8):return F(0)
 if x>=F(1,2):return p1(F(5,8))-p1(x)
 return c0-p0(x)
def cf(x):
 x=np.asarray(x); out=np.zeros_like(x,dtype=float); a=x<.5; b=(x>=.5)&(x<.625)
 out[a]=float(c0)-15/16*(x[a]-19/48*x[a]**3)
 y=x[b];out[b]=float(p1(F(5,8)))+1/(3*y)+19*y/24-361*y**3/2304
 return out
# Four disjoint radial bands in x=k/r, including zero support.
bounds=[F(0),F(1,4),F(1,2),F(5,8)]
psi_edge=(1-F(19,16)*F(5,8)**2)*(1/(3*F(5,8)**2)-F(19,48))
assert psi_edge==F(100467,409600)
rng=random.Random(41604)
for i in range(1000):
 rs=[F(rng.randrange(1,201),40) for _ in range(12)]; es=[F(rng.randrange(1,21),20) for _ in rs]; k=F(rng.randrange(1,101),20)
 xs=[k/r for r in rs]; ms=[r**3*e for r,e in zip(rs,es)]; actual=sum(m*c(x) for m,x in zip(ms,xs))
 def j(ids):
  b=sum(ms[t] for t in ids)
  return b*c(sum(ms[t]*xs[t] for t in ids)/b) if b else F(0)
 hi=[t for t,x in enumerate(xs) if x<F(5,8)]; far=[t for t in hi if xs[t]<=F(1,2)]; trans=[t for t in hi if xs[t]>F(1,2)]
 hinge=psi_edge*sum(ms[t]*(F(5,8)-xs[t]) for t in hi)
 jf=j(far)+j(trans); jc=j(hi); j0=j(list(range(len(rs))))
 exfar=sum(es[t]*(c0*rs[t]**3-F(15,16)*k*rs[t]**2+F(95,256)*k**3) for t in far)
 extr=sum(es[t]*(p1(F(5,8))*rs[t]**3+rs[t]**4/(3*k)+F(19,24)*k*rs[t]**2-F(361,2304)*k**3) for t in trans)
 assert exfar+extr==actual and actual>=exfar+j(trans)>=jf>=jc>=max(hinge,j0)
 assert (jc>0)==bool(hi)
parser=argparse.ArgumentParser();parser.add_argument('archive_dir',type=Path,nargs='?',default=Path('/mnt/data'));args=parser.parse_args()
results=[]
for path in sorted(args.archive_dir.glob('unified01_*.zip')):
 with zipfile.ZipFile(path) as z:
  assert z.testzip() is None
  rows=json.loads(z.read('trace.json')); a=np.load(io.BytesIO(z.read('final_field.npz')));u=a['u']; n=int(a['n']);nu=float(a['nu']);
  ks=np.broadcast_arrays(fftfreq(n,1/n)[:,None,None],fftfreq(n,1/n)[None,:,None],rfftfreq(n,1/n)[None,None,:]);r=np.sqrt(sum(k*k for k in ks)); wt=np.ones(n//2+1);wt[1:-1]=2;e=.5*np.sum(abs(u)**2,axis=0)*wt; Z=np.sum(r*r*e);B=np.sum(r**3*e)
  assert abs(B-rows[-1]['B'])<1e-8*max(1,B)
  cases=[]
  for k in [2.,4.,6.,8.,12.,rows[-1]['quantile']['K']]:
   x=np.divide(k,r,out=np.full_like(r,10.),where=r>0);m=r**3*e;w=r*r/(r*r+k*k);H=np.sum(r*w*e);BH=np.sum(m*w);actual=float(np.sum(m*cf(x)))
   old=max(float(B*cf(k*Z/B)),float(BH*cf(k*np.sqrt(H/BH))))
   hi=x<.625;far=x<=.5;tr=hi&~far
   def j(mask):
    b=float(np.sum(m[mask]));return b*float(cf(np.sum(m[mask]*x[mask])/b)) if b>0 else 0.
   jhi=j(hi);jsplit=j(far)+j(tr);hinge=float(psi_edge)*np.sum(m[hi]*(.625-x[hi]));
   def mom(mask,p):return float(np.sum(e[mask]*r[mask]**p))
   exfar=float(c0)*mom(far,3)-15/16*k*mom(far,2)+95/256*k**3*mom(far,0)
   extr=float(p1(F(5,8)))*mom(tr,3)+mom(tr,4)/(3*k)+19/24*k*mom(tr,2)-361/2304*k**3*mom(tr,0)
   exact=exfar+extr;hybrid=exfar+j(tr);best=max(old,hybrid);tol=1e-10*max(1,B,actual)
   assert abs(exact-actual)<=tol and actual+tol>=best and hybrid+tol>=jsplit>=jhi-tol and jhi+tol>=hinge and jhi+tol>=B*cf(k*Z/B)
   cases.append(dict(k=float(k),actual=actual,old=old,hinge=float(hinge),conditional=jhi,split=jsplit,hybrid=hybrid,exact_moments=exact,best=best,ratio=best/actual if actual>0 else None))
  results.append(dict(file=path.name,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),n=n,nu=nu,cases=cases))
assert len(results)==8
cs=[c for a in results for c in a['cases']];adaptive=[a['cases'][-1] for a in results]
out=dict(scope='exact rational identities and floating-point archived final-field diagnostics, not PDE certificate',rational=1000,fields=len(results),cases=len(cs),improved=sum(c['best']>c['old']+1e-12 for c in cs),adaptive_positive=sum(c['conditional']>0 for c in adaptive),adaptive_old_positive=sum(c['old']>0 for c in adaptive),max_identity_defect=max(abs(c['actual']-c['exact_moments']) for c in cs),adaptive_min_conditional_ratio=min(c['conditional']/c['actual'] for c in adaptive),adaptive_min_hybrid_ratio=min(c['hybrid']/c['actual'] for c in adaptive),results=results)
Path(__file__).with_name('result.json').write_text(json.dumps(out,indent=2,default=lambda x:x.item())+'\n')
print({k:v for k,v in out.items() if k!='results'})
for a in results:
 c=a['cases'][-1]; print(a['file'], 'K',c['k'],'actual',c['actual'],'old',c['old'],'cond',c['conditional'],'hybrid',c['hybrid'],'ratio',c['ratio'])
