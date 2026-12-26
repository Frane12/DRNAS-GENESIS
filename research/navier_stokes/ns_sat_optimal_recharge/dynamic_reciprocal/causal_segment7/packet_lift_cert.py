#!/usr/bin/env python3
"""Independent integer recheck of all CORE panel rows and uniform R3 leakage certificates."""
from pathlib import Path
from fractions import Fraction as Q
import hashlib,json,argparse,itertools
p=argparse.ArgumentParser()
p.add_argument('--root',default='sat_profile_evidence')
p.add_argument('--out',default='packet_lift_certificate.json')
a=p.parse_args()
root=Path(a.root); panels=[]
for domain in sorted(root.glob('*/domain.json')):
 d=json.loads(domain.read_text()); refs=json.loads((domain.parent/'independent_reference.json').read_text())
 ks=list(map(tuple,d['k'])); sts=d['states']; allrows=[]
 for row in refs:
  choice=row['choice']; fields={}
  for k,states,j in zip(ks,sts,choice):
   re=[int(z[0]) for z in states[j]];im=[int(z[1]) for z in states[j]]
   assert sum(k[i]*re[i] for i in range(3))==sum(k[i]*im[i] for i in range(3))==0
   assert sum(z*z for z in re+im)<=25
   assert 0<sum(z*z for z in k)<=9
   if any(re+im):
    fields[k]=(re,im);fields[tuple(-x for x in k)]=(re,[-z for z in im])
  raw={}
  for k,(ur,ui) in fields.items():
   for l,(vr,vi) in fields.items():
    q=tuple(k[i]+l[i] for i in range(3))
    dr=sum(l[i]*ur[i] for i in range(3));di=sum(l[i]*ui[i] for i in range(3))
    z=raw.setdefault(q,[0]*6)
    for i in range(3):
     z[i]+=dr*vi[i]+di*vr[i]
     z[i+3]+=di*vi[i]-dr*vr[i]
  proj={}
  for q,z in raw.items():
   n=sum(k*k for k in q)
   if n==0:
    assert not any(z);continue
   qr=sum(q[i]*z[i] for i in range(3));qi=sum(q[i]*z[i+3] for i in range(3))
   c=[n*z[i]-q[i]*qr for i in range(3)]+[n*z[i+3]-q[i]*qi for i in range(3)]
   assert sum(q[i]*c[i] for i in range(3))==sum(q[i]*c[i+3] for i in range(3))==0
   if any(c):proj[q]=(n,c)
  P=0;energy=Q(0);Z=0;A=0;Tnl=Q(0)
  for k,(r,i0) in fields.items():
   n=sum(x*x for x in k);norm=sum(x*x for x in r+i0)
   energy+=Q(norm,2); Z+=n*norm;A+=n*n*norm
   if k in proj:
    den,c=proj[k];inner=sum(r[j]*c[j]+i0[j]*c[j+3] for j in range(3))
    P+=inner;Tnl+=Q(inner,den)
  assert Tnl==0 and P==row['P'] and energy==Q(row['E']) and Z==row['Z'] and A==row['A']
  off={k:v for k,v in proj.items() if k not in fields}
  assert len(off)==row['off_count'] and (not off)==row['closed']
  rank3=any(sum(a[i]*(b[(i+1)%3]*c[(i+2)%3]-b[(i+2)%3]*c[(i+1)%3]) for i in range(3))!=0 for a,b,c in itertools.combinations(fields,3))
  assert rank3==row['rank3']
  if off:
   # strongest exact real or imaginary component; denominator is |q|^2
   q,(den,c)=max(off.items(),key=lambda z:Q(max(map(abs,z[1][1])),z[1][0]))
   j=max(range(6),key=lambda j:abs(c[j]));margin=Q(abs(c[j]),den)
   assert margin>=Q(1,36)
   allrows.append(dict(choice=choice,rank3=rank3,P=P,q=q,component=j,numerator=c[j],denominator=den,margin=str(margin)))
  elif rank3 or P>0:
   raise AssertionError(('unexpected closed positive/rank3 row',domain.parent.name,choice))
 # uniform analytic estimates with R=3, B=5: leakage error<=256*1225*delta,
 # signed cubic transfer error<=4096*10**6*delta (after common positive bump integrals removed).
 delta=Q(1,10**12); off_err=256*1225*delta; p_err=4096*10**6*delta
 assert off_err<Q(1,72) and p_err<Q(1,2)
 panels.append(dict(panel=domain.parent.name,domain_sha256=hashlib.sha256(domain.read_bytes()).hexdigest(),
   reference_sha256=hashlib.sha256((domain.parent/'independent_reference.json').read_bytes()).hexdigest(),
   checked=len(refs),off_support_certified=len(allrows),rank3_certified=sum(x['rank3'] for x in allrows),
   positive_certified=sum(x['P']>0 for x in allrows),negative_certified=sum(x['P']<0 for x in allrows),
   min_component_margin=str(min(Q(x['margin']) for x in allrows)),witnesses=allrows))
 print({k:v for k,v in panels[-1].items() if k!='witnesses'})
summary=dict(delta=str(delta),leakage_error=str(off_err),cubic_error=str(p_err),dimension=3,
  exact_rows=sum(x['checked'] for x in panels),off_support_certified=sum(x['off_support_certified'] for x in panels),
  rank3_certified=sum(x['rank3_certified'] for x in panels),positive_certified=sum(x['positive_certified'] for x in panels),
  negative_certified=sum(x['negative_certified'] for x in panels),panels=panels,
  statement='For explicit smooth R3 packets of width δ, nonzero exterior nonlinear coefficients persist and strict cubic signs persist. Not a general regularity proof.')
Path(a.out).write_text(json.dumps(summary,separators=(',',':')))
print({k:v for k,v in summary.items() if k!='panels'})
