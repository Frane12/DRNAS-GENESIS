"""Full residual replay and continuation, exact rational Schur row bounds."""
import sys,json,hashlib
from pathlib import Path
from fractions import Fraction as F
from itertools import product
from math import isqrt
import numpy as np
base=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent.parent/'DRNAS_RAW_RESTART37'
sys.path.insert(0,str(base));import check as c
outdir=Path(__file__).resolve().parent
replay="--replay" in sys.argv[2:]
for line in (base/'SHA256SUMS').read_text().splitlines():
 sha,name=line.split(maxsplit=1);assert hashlib.sha256((base/name.lstrip('*')).read_bytes()).hexdigest()==sha
assert c.verify_base()==6976
n=10
S=sum(F(1,c.r2(k)**2) for k in product(range(-n,n+1),repeat=3) if any(k))+F(24,n)+F(2,3*n**3)
M=c.sqrtup(S); threshold=c.NU/M
scale=10**6; rad=16
K=np.array(list(product(range(-rad,rad+1),repeat=3)),dtype=np.int64); rr=np.sum(K*K,axis=1); K=K[rr>=11]; rr=np.sum(K*K,axis=1)
def rnum(rr):return np.where(rr<16,(4*rr-19)**2,45*(4*rr-19))
assert all(F(int(rnum(np.array([i]))[0]),192)==c.rweight(F(i)) for i in range(11,3*(rad+4)**2+1))
def upweight(p):return isqrt((38400*scale)**2//int(p))+1
W=np.zeros((len(K),len(c.LOW)),dtype=np.int64)
for j,q in enumerate(c.LOW):
 ss=np.sum((K-np.array(q))**2,axis=1); mask=(ss>=11)&((rr>=52)|(ss>=52))
 p=rnum(rr[mask])*rnum(ss[mask]); assert np.all(p>0)
 vals,inv=np.unique(p,return_inverse=True); W[mask,j]=np.array([upweight(x) for x in vals],dtype=np.int64)[inv]
# outside cube: |k|>=17, |k-q|>13, since |q|<4.
outer=upweight(int(rnum(np.array([17**2]))[0])*int(rnum(np.array([13**2]))[0]))
maxw=np.maximum(W.max(axis=0),outer)
Cw=c.sqrtup(sum(F(int(w)**2,scale**2)*F(c.r2(q))*c.L(q)**2/4 for w,q in zip(maxw,c.LOW)))
C=c.sqrtup(sum(F(c.r2(q))*c.L(q)**2 for q in c.LOW))/2

def rowbound(v,D,initial):
 coeff=[]
 for q in c.LOW:
  a,b,d=[x.get(q,c.ZERO) for x in v]; ctrl=[c.mul(2,a),c.add(c.mul(2,a),b),c.mul(2,c.add(c.add(a,b),d))]
  ref=c.mul(2,initial.get(q,c.ZERO)) if q in ((1,0,0),(-1,0,0)) else c.ZERO
  s=max(c.sq(c.sub(x,ref)) for x in ctrl)
  val=c.L(q)*c.sqrtup(F(c.r2(q)*s,4*D*D))/2
  coeff.append(int(c.up(val,scale)*scale))
 assert max(int(W.max()),outer)*sum(coeff)<2**63-1
 coeff=np.array(coeff,dtype=np.int64)
 return F(max(int((W@coeff).max()),outer*sum(map(int,coeff))),scale**2)

results=[]
for file in sorted(base.glob('reference_*.json')):
 ref=json.loads(file.read_text());A=F(ref['A']);dt=F(ref['dt']);D=int(ref['denominator']);p=c.Proposal();assert p.D==D
 initial=c.unpack(ref['initial']);assert initial==p.init(A);a=initial;delta=y=F(0);out=[]
 old=json.loads((base/file.name.replace('reference_','result_')).read_text()); frozen=list(ref['segments']); archive_count=len(frozen)
 if replay:
  archived=json.loads((outdir/('extended_'+file.name)).read_text()); assert all(archived[k]==ref[k] for k in ('A','dt','denominator','initial')) and archived['segments'][:archive_count]==frozen; frozen=archived['segments']
 for j in range(len(frozen) if replay else archive_count+25):
  if j<len(frozen):seg=frozen[j];mid=c.unpack(seg['mid']);end=c.unpack(seg['end'])
  else:
   mid=p.quant(p.rk(p.array(a),float(dt)/2));end=p.quant(p.rk(p.array(mid),float(dt)/2));frozen.append(dict(mid=c.pack(mid),end=c.pack(end)))
  v=c.polynomial(a,mid,end)
  for x in v:c.check_field(x)
  assert all(c.add(c.add(v[0].get(k,c.ZERO),v[1].get(k,c.ZERO)),v[2].get(k,c.ZERO))==end.get(k,c.ZERO) for k in set().union(*(set(d) for d in v),set(end)))
  r0,r1,count=c.residual(v,D,dt);G,B,drift,w=c.ref_bounds(v,D,initial)
  if j<len(old['rows']):
   o=old['rows'][j];assert (r0,r1,count,G,B,drift)==(F(o['residual_L2']),F(o['residual_H1']),o['modes_full_residual'],F(o['G']),F(o['B']),F(o['drift']))
  if 2*G*dt>=1:break
  delta=c.up((delta+dt*r0)*c.expup(G*dt));y=c.up((y+dt*(B*delta+r1))*c.expup(2*G*dt))
  theta_ref=rowbound(v,D,initial);theta=theta_ref+Cw*delta
  margin0=c.MU-c.PHI*(drift+C*delta);margin1=(1-theta)*c.DV*c.rweight((c.H-4)**2) if theta<1 else F(0)
  margin=max(margin0,margin1);ok=y<threshold and margin>0
  out.append(dict(step=j+1,t=str(dt*(j+1)),theta_ref=str(theta_ref),theta=str(theta),margin=str(margin),error_L2=str(delta),error_H1=str(y),residual_L2=str(r0),residual_H1=str(r1),modes_full_residual=count,ok=ok,archived=j<archive_count))
  print(A,j+1,float(dt*(j+1)),float(theta),float(y),ok,flush=True)
  if not ok:break
  a=end
 results.append(dict(A=str(A),dt=str(dt),source=file.name,sha256=hashlib.sha256(file.read_bytes()).hexdigest(),old_accepted=sum(x['ok'] for x in old['rows']),new_accepted=sum(x['ok'] for x in out),rows=out))
 if not replay:(outdir/('extended_'+file.name)).write_text(json.dumps({**ref,'segments':frozen},separators=(',',':'))+'\n')
 (outdir/('replay.json' if replay else 'extension.json')).write_text(json.dumps(dict(embedding_upper=str(M),threshold=str(threshold),weighted_error_constant=str(Cw),outer_weight=str(F(outer,scale)),rows=len(K),shifts=len(c.LOW),results=results),indent=2)+'\n')
