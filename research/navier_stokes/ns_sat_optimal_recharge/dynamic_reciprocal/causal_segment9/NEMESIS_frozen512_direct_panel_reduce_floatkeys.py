#!/usr/bin/env python3
"""Frozen direct panel reducer. Numerical guard only; independent reference required for nomination."""
import argparse,json,math,hashlib
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('input');p.add_argument('manifest');p.add_argument('out');a=p.parse_args()
obj=json.load(open(a.manifest));fs=[]
for sh in obj['shards']:fs+=json.load(open(Path(a.manifest).parent/sh['file']))['fields']
assert len(fs)==512
files=list(Path(a.input).rglob('result.json'));assert len(files)==16
rs=[]
for f in files:
 d=json.load(open(f));assert len(d['rows'])==32;rs+=d['rows']
rs.sort(key=lambda x:x['index']);assert [r['index'] for r in rs]==list(range(512))
assert all(r['field_sha']==s['field_sha'] and r['id']==s['id'] for r,s in zip(rs,fs))
nu=[float(x) for x in obj['nu_ladder']];group={};failure={};nom={str(v):{} for v in nu}
def inc(d,k,n=1):d[k]=d.get(k,0)+n
def rank(v,k,r,score,extra):
 rec=dict(index=r['index'],id=r['id'],family=r['family'],field_sha=r['field_sha'],score=score,**extra)
 nom[str(v)].setdefault(k,[]).append(rec)
for r in rs:
 g=group.setdefault(r['family'],dict(fields=0,evaluated=0,all_raw_pass=0,all_combined_pass=0,by_nu={str(x):dict(raw=0,derived=0,combined=0,unresolved=0) for x in nu}))
 g['fields']+=1
 if r['status']!='evaluated':
  inc(failure,r.get('reason','unknown'));[inc(x,'unresolved') for x in g['by_nu'].values()];continue
 g['evaluated']+=1
 g['all_raw_pass']+=int(all(x['gate'] for x in r['checks']))
 g['all_combined_pass']+=int(all(x['gate'] and x['derived_gate'] for x in r['checks']))
 for l,h,c in zip(r['low']['rows'],r['high']['rows'],r['checks']):
  v=float(l['nu']);gc=g['by_nu'][str(v)];gc['raw']+=int(c['gate']);gc['derived']+=int(c['derived_gate']);gc['combined']+=int(c['gate'] and c['derived_gate'])
  if not c['gate']:
   for k,x in c['raw_differences'].items():
    if x['scaled']>=1e-6:inc(failure,k)
   for t,y in [('low',l),('high',h)]:
    for k,z in y['raw_tangent_relative'].items():
     if z>=1e-6:inc(failure,t+'.tangent.'+k)
  if not(c['gate'] and c['derived_gate']):continue
  pp=min(l['physical']['product_log_rate'],h['physical']['product_log_rate']);z=max(l['physical']['z_e_raw'],h['physical']['z_e_raw'])
  if v>0:
   F=min(l['alpha']['F'],h['alpha']['F'])
   if F>0 and pp>0:
    extra=dict(F=F,product_log_rate=pp,z_e_raw_upper=z)
    rank(v,'max_positive_F_and_product',r,F,extra)
    if z<0:rank(v,'negative_pressure_and_positive_F',r,F,extra)
    for name in ['Qsp','QKsp']:
     A=l['terms'][name]['raw_sum'];B=h['terms'][name]['raw_sum']
     if A*B>0 and min(abs(A),abs(B))>10*abs(A-B):
      rat=min(sum(abs(x) for x in l['terms'][name]['raw'].values())/abs(A),sum(abs(x) for x in h['terms'][name]['raw'].values())/abs(B))
      rank(v,'guarded_cancellation_'+name,r,rat,dict(extra,raw_sum_range=[min(A,B),max(A,B)]))
  else:
   x=min(l['physical']['raw_geometric_rate'],h['physical']['raw_geometric_rate'])
   if pp>0 and x>0:rank(v,'Euler_raw_positive_product_and_geometry',r,min(l['physical']['raw_geometric_prime'],h['physical']['raw_geometric_prime']),dict(product_log_rate=pp,raw_geometric_rate=x,z_e_raw_upper=z))
for n in nom:
 for k in nom[n]:nom[n][k]=sorted(nom[n][k],key=lambda x:(-x['score'],x['index']))[:5]
total=dict(fields=sum(x['fields'] for x in group.values()),evaluated=sum(x['evaluated'] for x in group.values()),all_raw_pass=sum(x['all_raw_pass'] for x in group.values()),all_combined_pass=sum(x['all_combined_pass'] for x in group.values()),by_nu={str(v):{k:sum(x['by_nu'][str(v)][k] for x in group.values()) for k in ['raw','derived','combined','unresolved']} for v in nu})
out=dict(scope='Direct independent program two padded grid control raw seven+five and separate derived tangent; numeric observed ranges, not rigorous intervals. All512 exact hashes, no physical rejection of unresolved cases. Nominations PROVISIONAL pending separate reference output, no evolution before reference gate.',panel_sha=obj['panel_sha'],total=total,group=group,failure_counts=failure,provisional_nominations=nom)
json.dump(out,open(a.out,'w'),sort_keys=True);print('NEMESIS_FROZEN512_REDUCED',json.dumps(out),flush=True)
