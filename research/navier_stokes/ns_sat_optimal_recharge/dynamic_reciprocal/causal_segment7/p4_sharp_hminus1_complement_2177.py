#!/usr/bin/env python3
"""Read the actual P4 rational scalar-projection certificate, no propagation/reset.
All inequalities and classifications use exact Fraction endpoints.
The optimization is conditional on the actual Gram budget, not an energy-only bound.
"""
import json,sys,math
from fractions import Fraction as F
sys.set_int_max_str_digits(0)
def dec(x):
 if isinstance(x,dict):
  if set(x)=={'exact','preview'}:return F(x['exact'])
  return {k:dec(v) for k,v in x.items()}
 if isinstance(x,list):return [dec(v) for v in x]
 return x
def enc(x):
 if isinstance(x,F): return {'exact':str(x),'preview':float(x)}
 if isinstance(x,dict):return {k:enc(v) for k,v in x.items()}
 if isinstance(x,(tuple,list)):return [enc(v) for v in x]
 return x
def iv(x):return [F(x),F(x)]
def add(a,b):return [a[0]+b[0],a[1]+b[1]]
def neg(a):return [-a[1],-a[0]]
def sub(a,b):return add(a,neg(b))
def mul(a,b):
 z=[x*y for x in a for y in b];return [min(z),max(z)]
def sc(a,c):return mul(a,iv(c))
def div(a,b):assert b[0]>0;return mul(a,[1/b[1],1/b[0]])
def sq(a):
 if a[0]>=0:return [a[0]**2,a[1]**2]
 if a[1]<=0:return [a[1]**2,a[0]**2]
 return [F(0),max(a[0]**2,a[1]**2)]
def sqrt(a,d=10**14):
 assert a[0]>=0
 lo=math.isqrt(a[0].numerator*d*d//a[0].denominator)
 hi=math.isqrt(a[1].numerator*d*d//a[1].denominator)
 if F(hi*hi,d*d)<a[1]:hi+=1
 return [F(lo,d),F(hi,d)]
def mini(a,b):return [min(a[0],b[0]),min(a[1],b[1])]
def maxi(a,b):return [max(a[0],b[0]),max(a[1],b[1])]
def inter(a,b):
 r=[max(a[0],b[0]),min(a[1],b[1])];assert r[0]<=r[1],(a,b);return r
def sign(a):return 'positive' if a[0]>0 else ('negative' if a[1]<0 else ('zero' if a[0]==a[1]==0 else 'undecided'))
def react(K,eta,zeta,delta):return add(add(mul(add(add(iv(4),K),delta),eta),zeta),sc(sq(delta),F(1,2)))
def calc(r,initial=False):
 get=lambda k:iv(r[k]) if initial else r[k]
 K,chi,ct,d0,c,v,zeta=[get(k) for k in ('K','chi','Ctilde','d0','c','Vminus1','zeta')]
 # Exact d0*c = U/(2nu^2 Z^2); eta + Ctilde^2/2 recovers actual uncentered Gram budget.
 eta=mul(mul(d0,c),v);delta=sub(sub(ct,chi),K);L=add(eta,sc(sq(ct),F(1,2)))
 gap=sub(K,iv(1));gap=[max(F(0),gap[0]),gap[1]]
 cov=sc(mul(gap,eta),2)
 # Covariance requires delta^2 <= cov. Intersect before computing response.
 mag=sqrt(cov)
 delta=inter(delta,[-mag[1],mag[1]])
 saturation=inter(div(sq(delta),cov),[F(0),F(1)]) if cov[0]>0 else None
 den=sc(gap,2);num=sq(add(sc(K,2),iv(3)))
 threshold=div(num,den) if den[0]>0 else None
 # threshold test without division; valid in K=1 degeneracy too.
 threshold_margin=sub(num,mul(den,eta))
 actual=react(K,eta,zeta,delta)
 # Fixed eta response: admissible delta interval is
 # [-sqrt(2(K-1)eta),sqrt(...)] intersect [-sqrt(2(L-eta))-chi-K,+sqrt(...)-chi-K].
 # Preserve L-eta=Ctilde^2/2 exactly rather than subtracting separate interval endpoints.
 gram=sqrt(sq(ct))
 lo=maxi(neg(mag),sub(sub(neg(gram),chi),K))
 hi=mini(mag,sub(sub(gram,chi),K))
 assert lo[0]<=hi[1]
 # The convex quadratic has unconstrained minimizer -eta, project it onto the feasible interval.
 optdelta=maxi(lo,mini(hi,neg(eta)))
 optimum=react(K,eta,zeta,optdelta)
 # Actual response must be >= pointwise optimized response; tighten only rigorous lower bound.
 if initial:
  assert sq(delta)[1]<=cov[1]
  assert lo[0]<=delta[0]<=hi[1]
  assert actual[1]>=optimum[0]
  # Check Gram identity independently from raw reference H^-1 norm, obtained by C^2/U + V_-1.
  raw=N=F(r['Vminus1'])+F(r['C'])**2/F(r['U'])
  independent=F(r['d0'])*F(r['c'])*raw
  assert L[0]==L[1]==independent
 return dict(eta=eta,delta=delta,zeta=zeta,K=K,chi=chi,Ctilde=ct,gram_budget=L,covariance_budget=cov,covariance_saturation=saturation,threshold=threshold,threshold_margin=threshold_margin,actual_reaction=actual,fixed_eta_delta_lower=lo,fixed_eta_delta_upper=hi,fixed_eta_min_delta=optdelta,fixed_eta_min_reaction=optimum)
j=dec(json.load(open(sys.argv[1])));assert j['summary']['rows']==100 and len(j['rows'])==100
initial=calc(j['initial'],True);rows=[]
for i,r in enumerate(j['rows']):
 assert r['index']==i and r['start']==F(i,10000) and r['end']==F(i+1,10000)
 o=calc(r);o.update(index=i,dependency=r['dependency'],start=r['start'],end=r['end']);rows.append(o)
keys=('eta','delta','threshold_margin','actual_reaction','fixed_eta_min_reaction')
summary={k:{s:sum(sign(r[k])==s for r in rows) for s in ('positive','negative','zero','undecided')} for k in keys}
summary['strict_favorable_threshold']=summary['threshold_margin']['positive']
summary['strict_outside_threshold']=summary['threshold_margin']['negative']
summary['certified_saturation_rows']=sum(r['covariance_saturation'] is not None for r in rows)
print('SHARP_HMINUS1_T0',json.dumps(enc(initial)),flush=True)
print('SHARP_HMINUS1_FIRST',json.dumps(enc(rows[0])),flush=True)
print('SHARP_HMINUS1_SUMMARY',json.dumps(enc(summary)),flush=True)
json.dump(enc(dict(scope='same actual periodic P4 prefix; no H4, propagation or R3 transfer; conditional response bound using actual Gram budget only',checkpoint_payload=j['checkpoint_payload'],chain_terminal=j['chain_terminal'],source_artifact=17974741664,initial=initial,rows=rows,summary=summary)),open(sys.argv[2],'w'),sort_keys=True)
