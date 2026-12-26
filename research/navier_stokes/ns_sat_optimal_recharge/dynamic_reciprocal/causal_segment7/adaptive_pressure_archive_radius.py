import json,csv,math,os,subprocess,zipfile,tempfile,hashlib
from pathlib import Path
ARTS=json.loads(r'''{"51824714784":[{"name":"axial-angular-evasion-spatial-half-N48","id":17864917600},{"name":"axial-angular-evasion-half-N32","id":17864643492},{"name":"axial-angular-evasion-primary-N32","id":17864297347},{"name":"axial-angular-evasion-spatial-N48","id":17864127669}],"51825248955":[{"name":"axial-perturb-e0.01-N32-half","id":17864261561},{"name":"axial-perturb-e0.000001-N32-half","id":17864043048},{"name":"axial-perturb-e0.0001-N32-half","id":17863958167},{"name":"axial-perturb-e0.000001-N48-spatial","id":17863789494},{"name":"axial-perturb-e0.01-N48-spatial","id":17863772555},{"name":"axial-perturb-e0.01-N64-spatial","id":17863494563},{"name":"axial-perturb-e0.0001-N48-spatial","id":17863493937},{"name":"axial-perturb-e0.000001-N32-primary","id":17863168468},{"name":"axial-perturb-e0.01-N32-primary","id":17862769561},{"name":"axial-perturb-e0.0001-N32-primary","id":17862579926}],"51807601452":[{"name":"pressure-history-primary","id":17857695254},{"name":"pressure-history-temporal-half","id":17857402582},{"name":"pressure-history-spatial","id":17857177522}],"51808495943":[{"name":"pressure-history-N128-primary","id":17858370140},{"name":"pressure-history-N128-temporal-half","id":17857877965}],"51808697984":[{"name":"pressure-history-independent-spatial-N160","id":17862253663},{"name":"pressure-history-overlap-spatial-N80","id":17857950494},{"name":"pressure-history-overlap-half-N64","id":17857517268},{"name":"pressure-history-overlap-primary-N64","id":17856808393}],"51823706410":[{"name":"pressure-positive-native-half-N160","id":17867982052},{"name":"pressure-positive-native-primary-N160","id":17866911540},{"name":"pressure-positive-native-spatial-N192","id":17866400047}]}''')
R={}
meta=[]
for run,items in ARTS.items():
 for a in items:
  name=a['name']; file=Path('/tmp')/f"{a['id']}.zip"
  try:
   with file.open('wb') as f: subprocess.run(['gh','api',f"repos/{os.environ['GITHUB_REPOSITORY']}/actions/artifacts/{a['id']}/zip"],stdout=f,check=True)
   sha=hashlib.sha256(file.read_bytes()).hexdigest()
   records=[]
   with zipfile.ZipFile(file) as z:
    names=[x for x in z.namelist() if x.endswith('trace.jsonl')]
    for x in names:
     for line in z.read(x).splitlines():
      try:
       q=json.loads(line)
       if isinstance(q,dict) and 'Z' in q and ('A2' in q or 'D' in q):records.append(q)
      except Exception:pass
   records.sort(key=lambda q:q['t'])
   R[name]=records
   meta.append(dict(run=run,name=name,id=a['id'],sha256=sha,trace_names=names,rows=len(records)))
   print('ARTIFACT',name,len(records),flush=True)
  except Exception as ex:
   meta.append(dict(run=run,name=name,id=a['id'],error=repr(ex)))
   print('FAIL',name,repr(ex),flush=True)
  finally:file.unlink(missing_ok=True)
PARENTS={'pressure-history-N128-primary':'pressure-history-primary','pressure-history-N128-temporal-half':'pressure-history-temporal-half','pressure-history-overlap-spatial-N80':'pressure-history-primary','pressure-history-overlap-half-N64':'pressure-history-primary','pressure-history-overlap-primary-N64':'pressure-history-primary','pressure-history-independent-spatial-N160':'pressure-history-spatial','pressure-positive-native-half-N160':'pressure-history-independent-spatial-N160','pressure-positive-native-primary-N160':'pressure-history-independent-spatial-N160','pressure-positive-native-spatial-N192':'pressure-history-independent-spatial-N160'}
def hist(name,t):
 rows=R.get(name,[])
 p=PARENTS.get(name)
 if not rows:return [],False
 anchor=rows[0]['t']
 pref,ok=hist(p,min(t,anchor)) if p else ([],abs(anchor)<1e-10)
 return pref+[q for q in rows if q['t']<=t+1e-12],ok
out=Path('radius_output');out.mkdir(exist_ok=True)
allrows=[]
for run,items in ARTS.items():
 for a in items:
  name=a['name'];rs=R.get(name,[])
  nu=1/46750 if name.startswith('pressure-') else .001
  if not rs:continue
  prefix,ok=hist(name,rs[0]['t'])
  if not prefix or abs(prefix[0]['t'])>1e-10:continue
  Z0=prefix[0]['Z']
  for q in rs:
   prev,complete=hist(name,q['t'])
   M=max(p['Z'] for p in prev)
   Z=q['Z'];A2=q.get('A2',q.get('D',0)/nu)
   if A2<=0:continue
   allrows.append(dict(run=run,artifact=name,t=q['t'],Z=Z,Z0=Z0,A2=A2,M_sample=M,ratio=math.sqrt((M**3/A2+M/Z)/Z0**3),H=q.get('H'),Sprime=q.get('crit_rate'),pair_pressure=q.get('crit_pressure'),rawPressure=q.get('rawPressure'),scope='sampled_prefix_from_t0' if complete else 'lower_record_incomplete_prefix'))
keys=['run','artifact','t','Z','Z0','A2','M_sample','ratio','H','Sprime','pair_pressure','rawPressure','scope']
with (out/'adaptive_pressure_archive_radius.csv').open('w') as f:
 w=csv.DictWriter(f,keys);w.writeheader();w.writerows(allrows)
summary=[]
for name in R:
 a=[x for x in allrows if x['artifact']==name]
 if a:summary.append(dict(artifact=name,rows=len(a),scope=a[0]['scope'],Z0=a[0]['Z0'],start=a[0]['t'],end=a[-1]['t'],max_ratio=max(q['ratio'] for q in a),start_ratio=a[0]['ratio'],end_ratio=a[-1]['ratio']))
(out/'manifest.json').write_text(json.dumps({'artifacts':meta,'summary':summary,'rows':len(allrows),'source_reconstruction':'not computed: scalar pair pressure is not projected compact source'},indent=2))
print('RADIUS_SUMMARY',json.dumps(summary),flush=True)
