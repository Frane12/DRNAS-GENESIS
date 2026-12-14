"""RAW-ERROR-HEAT32. Exact rational a-posteriori high-frequency error bounds.
Periodic [0,2pi]^3, normalized mean; requires frozen SEGMENT26 parent.
No new DNS, no independent re-proof of inherited PDE bootstrap. R3 analytic only.
"""
from pathlib import Path
import sys, json, hashlib
from statistics import median
BASE32=Path(__file__).resolve().parent
PARENT32=BASE32/'archive' if (BASE32/'archive'/'check26.py').exists() else BASE32.parent/'RAW-SIGNED-SEGMENT26'
sys.path.insert(0,str(PARENT32))
from check26 import *

# Coarse explicit full-lattice constant, proof in note; never truncate tails.
C_LATTICE=F(667)
assert 3*385**2<667**2

def shifted_error(p,R,a,b):
 # upper |p| -> lower cutoff. Using strict inequality only where positive.
 s=R-rt(q2(p))
 return min(a,b/s) if s>0 else a

def maxsig(s,nu,T):
 j,r=envelope(s)
 return peak(j,nu*r,T)

def kernel(R,nu,h):
 # bound time integral of sup_{r>=R} r exp(-nu*r^2*t)
 # exp(1)>8/3; sqrt(2h/(e nu)) <= sqrt(3h/(4 nu))
 if 2*nu*R*R*h<=1:return rt(3*h/(4*nu))
 return up((2*exint(F(1,2))[1]-exint(nu*R*R*h)[0])/(nu*R))

def cap_from_amps(amps,res,R,nu,T,a,b):
 # sup in whole window, initial error zero; first term residual, second nonlinear error.
 mixed=2*sum(x*shifted_error(p,R,a,b) for p,x in amps.items())
 selfterm=rt(C_LATTICE/R)*b*b
 residual=up(sum(rt(sq)*maxsig(sig,nu,T) for sig,sq in res.items()))
 # F integral: <= min(T,1/(nu R²)); tensor integral <= min(kernel,2/(nu R)).
 raw=up(min(T,1/(nu*R*R))*residual+kernel(R,nu,T)*(mixed+selfterm))
 baseline=min(a,b/R)
 return min(raw,baseline),raw,baseline,residual,up(mixed),up(selfterm)

def residue_groups(f,R):
 groups=defaultdict(F)
 for (sig,q),v in f.items():
  if q2(q)>=R*R:groups[sig]+=dot(v,v)
 return groups

def bounds_one(prm,oldrows):
 geo,A,h,K,nu=prm;T=1/(nu*K*K)
 a0=initial(geo,A,h,K);n=conv(a0,a0);p=picard(a0,n);v={**a0,**p}
 f={key:mul(-1,x) for key,x in conv(v,v).items() if key[0][1]};verify(f)
 old=oldrows[0];assert old['boot'] and all(x['boot'] for x in oldrows)
 a,b=F(old['E0']),F(old['E1']);assert 8*b<nu and a>0 and b>0
 assert all(F(x['E0'])==a and F(x['E1'])==b for x in oldrows)
 al=mode_amplitudes(a0,nu,T);bl=mode_amplitudes(p,nu,T)
 amps={q:al.get(q,0)+bl.get(q,0) for q in set(al)|set(bl)}
 caps={}
 for factor in (F(1,2),F(1),F(2),F(4),F(8),F(16),F(32)):
  R=K*factor;res=residue_groups(f,R)
  cap,raw,baseline,rf,mixed,selfterm=cap_from_amps(amps,res,R,nu,T,a,b)
  assert cap<=baseline
  nv=sum(q2(q)>=R*R for q in amps)
  caps[factor]=dict(R=str(R),cap=str(cap),raw=str(raw),baseline=str(baseline),ratio=float(cap/baseline),residual=str(rf),mixed_tensor=str(mixed),self_tensor=str(selfterm),reference_modes=nv,residual_modes=len({q for _,q in f if q2(q)>=R*R}))
  if nv==0:
   caps[factor]['absolute_action_cap']=str(c*R*cap*cap/(2*nu*nu))
   caps[factor]['old_absolute_action_cap']=str(c*R*baseline*baseline/(2*nu*nu))
 Ehalf=F(caps[F(1,2)]['cap']);Ek=F(caps[F(1)]['cap'])
 actions=[]
 for soft,o in zip((False,True),oldrows):
  CU=1 if soft else 4;B0=F(o['B0']) if 'B0' in o else sum(weight(q,K,soft)[0]*dot(x,x)/2 for (_,q),x in a0.items());assert B0>0
  BU=rt(sum(weight(q,K,soft)[0]*x*x for q,x in amps.items()));VU=rt(sum(abs(weight(q,K,soft)[1])*x*x for q,x in amps.items()))
  EU0=min(a,rt(CU)*b/K);H0=min(rt(c)*EU0,rt(max(c/4,rho*CU))*b/K)
  EU=min(EU0,Ehalf);Hnew=min(H0,rt(c)*EU,rt(c*Ek**2+rho*Ehalf**2))
  old_delta=min(c*(BU*EU0+EU0*EU0/2),VU*H0+H0*H0/2)
  new_delta=min(c*(BU*EU+EU*EU/2),VU*Hnew+Hnew*Hnew/2)
  oldS=F(o['S']);av=F(o['signed_Av']);S=min(oldS,up(av+2*new_delta/B0))
  assert S<=oldS and new_delta<=old_delta
  actions.append(dict(soft=soft,old_S=str(oldS),new_S=str(S),old_pass=o['passed'],new_pass=S<threshold,delta_ratio=float(new_delta/old_delta)))
 return dict(geo=geo,A=str(A),h=str(h),K=K,nu=str(nu),T=str(T),E0=str(a),E1=str(b),caps={str(k):x for k,x in caps.items()},actions=actions)

def main():
 ledger=PARENT32/'results26_32.json';assert hashlib.sha256(ledger.read_bytes()).hexdigest()=='429c8e2639764026811cd78c9597cec4919eb254b57d1ccb16c0c357e397ed34'
 old=json.loads(ledger.read_text())['rows'];index={(r['geo'],F(r['A']),F(r['h']),r['K'],F(r['nu']),r['soft']):r for r in old}
 rows=[]
 for prm in product((1,2,3),(F(1,100),F(1,10)),(F(1,1000),F(1,20)),(4,8),(F(1,50),F(2,25))):
  o=[index[(*prm,s)] for s in (False,True)]
  if o[0]['boot']:rows.append(bounds_one(prm,o))
  else:assert not o[1]['boot']
 assert len(rows)==28
 caps={}
 for fac in ('1/2','1','2','4','8','16','32'):
  rr=[x['caps'][fac] for x in rows];caps[fac]=dict(count=len(rr),improved=sum(F(x['cap'])<F(x['baseline']) for x in rr),median_ratio=median(x['ratio'] for x in rr),minimum_ratio=min(x['ratio'] for x in rr),zero_residual=sum(x['residual_modes']==0 for x in rr))
  ab=[x for x in rr if 'absolute_action_cap' in x];caps[fac]['absolute_cases']=len(ab)
  if ab:caps[fac]['median_absolute_ratio']=median(float(F(x['absolute_action_cap'])/F(x['old_absolute_action_cap'])) for x in ab)
 acts=[x for r in rows for x in r['actions']];stats=dict(parameters=len(rows),tail_bounds=len(rows)*7,actions=len(acts),old_pass=sum(x['old_pass'] for x in acts),new_pass=sum(x['new_pass'] for x in acts),improved_actions=sum(F(x['new_S'])<F(x['old_S']) for x in acts),caps=caps)
 out=dict(stats=stats,rows=rows);(BASE32/'results32.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(stats,indent=2))
if __name__=='__main__':main()
