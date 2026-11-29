"""Frozen-source synthetic panel. Labels and hidden maps not passed to run()."""
import json,random,copy,hashlib,time
from pathlib import Path
from collections import Counter
import sympy as s
from transform_engine import run,terms,x,y,u,v
from audit_transform import verify
from audit_reasoning import parse
from audit_discovery import digest
from discovery_engine import run as old_run
SOURCES=['transform_engine.py','audit_transform.py','benchmark_transform.py']
def panel(seed):
 rng=random.Random(seed);out=[]
 for family in ['linear_mix','cubic_shear_linear_dynamics','quadratic_shear_cubic_dynamics','unstable','nonseparable_focus']:
  for i in range(20):
   while True:
    M=s.Matrix(2,2,[rng.choice([-3,-2,-1,1,2,3]) for _ in range(4)])
    if M.det()!=0:break
   a,b=rng.sample(range(1,30),2);q=rng.choice([-3,-2,-1,1,2,3]);j=rng.choice([-2,-1,1,2]);U,V=M*s.Matrix([x,y]);p=0*u;F=-a*u**3;G=-b*v**3;expect='GLOBAL_ASYMPTOTIC'
   if family=='cubic_shear_linear_dynamics':p=q*u**3+j*u**2;G=-b*v
   if family=='quadratic_shear_cubic_dynamics':p=q*u**2;G=-b*v**3
   if family=='unstable':p=q*u**2;F=a*u**3;G=-b*v;expect='UNSTABLE_ORIGIN'
   if family=='nonseparable_focus':
    F=-a*u-b*v-u*(u*u+v*v);G=b*u-a*v-v*(u*u+v*v);expect='UNKNOWN'
   sub={u:U,v:V+p.subs(u,U)};Fu=s.expand(F.subs(sub,simultaneous=True));Gv=s.expand(G.subs(sub,simultaneous=True)-s.diff(p,u).subs(u,U)*Fu);fs=M.inv()*s.Matrix([Fu,Gv]);t={'n':2,'degree':6,'field':[terms(f,(x,y)) for f in fs]}
   out.append({'family':family,'expected':expect,'task':t})
 assert len({digest(r['task']) for r in out})==100
 return out

def main():
 source={p:hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in SOURCES};Path('transform_frozen_hashes.json').write_text(json.dumps(source,indent=2));items=panel(27041);Path('transform_panel.json').write_text(json.dumps(items,indent=2));stats=Counter();groups={};rows=[];tamper=0;started=time.monotonic()
 for i,row in enumerate(items):
  t=row['task'];r=run(t,seconds=10,budget=100);cs=r['certificates'];assert all(verify(t,c) for c in cs);claim=cs[0]['claim'] if cs else 'UNKNOWN'
  for c in cs:
   for field in ['forward','inverse','normal_field','task_sha256','claim']:
    bad=copy.deepcopy(c)
    if field=='task_sha256':bad[field]='0'*64
    elif field=='claim':bad[field]='UNSTABLE_ORIGIN' if c[field]!='UNSTABLE_ORIGIN' else 'GLOBAL_ASYMPTOTIC'
    else:bad[field][0].append(['1',[1,0]])
    assert not verify(t,bad),(field,c);tamper+=1
  direct=all(not any(e[1-i] for e in parse(p,2,9)) for i,p in enumerate(t['field']))
  old_supported=all(sum(e)<=5 for p in t['field'] for c,e in p)
  old=None
  if old_supported:
   old=old_run(t,seconds=3,budget=2000);old=any(c.get('claim')=='global_asymptotic' for c in old['certificates'])
  stats['certified']+=bool(cs);stats['matches']+=claim==row['expected'];stats['direct_separable']+=direct;stats['old_supported']+=old_supported;stats['old_stability_proofs']+=bool(old);stats['new_stable']+=claim=='GLOBAL_ASYMPTOTIC';stats['new_unstable']+=claim=='UNSTABLE_ORIGIN';stats['unknown']+=claim=='UNKNOWN';stats['old_supported_stable_cases']+=old_supported and row['expected']=='GLOBAL_ASYMPTOTIC';stats['new_stable_on_old_domain']+=old_supported and claim=='GLOBAL_ASYMPTOTIC'
  g=groups.setdefault(row['family'],Counter());g['n']+=1;g[claim]+=1;g['old_supported']+=old_supported;g['old_stable']+=bool(old);g['direct_separable']+=direct
  rows.append(dict(row,result=r,old_supported=old_supported,old_stability=old,direct_separable=direct));print(i+1,row['family'],claim,'old:',old,flush=True)
  Path('transform_results_partial.json').write_text(json.dumps(rows,indent=2))
 replay=[]
 for row in json.loads(Path('discovery_transfer_results.json').read_text()):
  if row['family']!='sheared nonhyperbolic system':continue
  r=run(row['task']);assert all(verify(row['task'],c) for c in r['certificates']);assert r['certificates'][0]['claim']=='GLOBAL_ASYMPTOTIC';replay.append({'task':row['task'],'old_status':row['result']['status'],'result':r})
 result={'stats':dict(stats),'groups':{k:dict(v) for k,v in groups.items()},'tampered_rejected':tamper,'replay':replay,'rows':rows,'source_hashes':source,'elapsed_s':time.monotonic()-started}
 assert source=={p:hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in SOURCES}
 Path('transform_results.json').write_text(json.dumps(result,indent=2));print(json.dumps({k:v for k,v in result.items() if k not in ('rows','replay')},indent=2))
if __name__=='__main__':main()
