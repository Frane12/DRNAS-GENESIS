"""Exact scoped replay of archived YM128 parameter grid and fresh YM55 rational jets."""
import copy,csv,io,json,random,subprocess,sys,tempfile,zipfile,sqlite3
from pathlib import Path
from fractions import Fraction as F
from nhc_verify import check
from ym_su2 import run as su2
from ym_static_mixture import run as mixture
ROOT=Path(__file__).resolve().parent;ARCH=ROOT.parent/'research_archive'/'ym'
rows=[]
def record(group,name,ok):rows.append({'group':group,'name':str(name),'pass':bool(ok)})
with zipfile.ZipFile(ARCH/'DRNAS_YM128_nelokalna_gravitacija.zip') as z:
 archived=list(csv.DictReader(io.StringIO(z.read('catalog.csv').decode())))
valid=0
for row in archived:
 t={'jumps':[p.split(':') for p in row['terms'].split(';') if p]};c=mixture(t);v=check('ym_static_mixture',t,c);want='STATIC_MIXTURE_PARAMETERS_VALID' if row['status']=='CERTIFIED_static' else 'STATIC_MIXTURE_PARAMETERS_INVALID';valid+=want.endswith('_VALID')
 # Archived variance was serialized as floating point; the dyadic values here are exact.
 record('static_archive_exact',row['id'],v.get('accepted') is True and c['status']==want and F(c['a'])==F(row['a']) and F(c['formal_variance'])==F(row['variance_S']))
 f=copy.deepcopy(c);f['a']=str(F(f['a'])+1);record('static_forged_normalization',row['id'],check('ym_static_mixture',t,f)=={'accepted':False})
 f=copy.deepcopy(c);f['status']='STATIC_MIXTURE_PARAMETERS_INVALID' if want.endswith('_VALID') else 'STATIC_MIXTURE_PARAMETERS_VALID';record('static_forged_claim',row['id'],check('ym_static_mixture',t,f)=={'accepted':False})
r=random.Random(55030)
for i in range(96):
 def vec():return [str(F(r.randrange(-12,13),r.randrange(1,8))) for j in range(3)]
 t={k:vec() for k in ('A_mu','A_nu','d_mu_A_nu','d_nu_A_mu')};t['g']=str(F(r.randrange(1,8),r.randrange(1,5)));c=su2(t)
 record('su2_exact',i,check('ym_su2',t,c).get('accepted') is True)
 f=copy.deepcopy(c);f['components'][i%3]=str(F(f['components'][i%3])+1);record('su2_forged_component',i,check('ym_su2',t,f)=={'accepted':False})
 f=copy.deepcopy(c);f['components'][0]={'claim':'mass gap proved'};record('su2_nested_injection',i,check('ym_su2',t,f)=={'accepted':False})
for t in [{'jumps':[['0','1/2']]},{'jumps':[['1','-1']]},{'jumps':[['1','1']]},{'jumps':[]}]:
 c=mixture(t);record('static_domain',t,check('ym_static_mixture',t,c).get('accepted') is True and c['status']==('STATIC_MIXTURE_PARAMETERS_VALID' if not t['jumps'] else 'STATIC_MIXTURE_PARAMETERS_INVALID'))
with tempfile.TemporaryDirectory() as tmp:
 p=Path(tmp);db=p/'proofs.db';task=p/'task.json';cert=p/'cert.json'
 def cli(engine,args=[]):
  proc=subprocess.run([sys.executable,str(ROOT/'run_all.py'),engine,str(task),'--seconds','8',*args],capture_output=True,text=True,timeout=20);return json.loads(proc.stdout)
 for engine in ('ym_su2','ym_static_mixture'):
  t=json.loads((ROOT/('example_'+engine+'.json')).read_text());task.write_text(json.dumps(t));a=cli(engine,['--memory',str(db)]);record('live_write',engine,a['status']=='PASS' and a.get('memory',{}).get('write')=='VERIFIED')
  b=cli(engine,['--memory',str(db),'--memory-only']);record('live_replay',engine,b['status']=='PASS' and a['verified_claims']==b['verified_claims'])
  c=copy.deepcopy(a['verified_claims'][0]['certificate']);c['fabricated_claim']='physical discovery';cert.write_text(json.dumps(c));d=cli(engine,['--audit',str(cert)]);record('live_injection',engine,d['status']=='UNKNOWN' and not d['verified_claims'])
  with sqlite3.connect(db) as con:
   stored=json.loads(con.execute('SELECT payload FROM proofs WHERE engine=?',(engine,)).fetchone()[0]);stored['certificates'][0]['fabricated_claim']='physical discovery';con.execute('UPDATE proofs SET payload=? WHERE engine=?',(json.dumps(stored),engine))
  d=cli(engine,['--memory',str(db),'--memory-only']);record('live_memory_forgery',engine,d['status']=='UNKNOWN' and not d['verified_claims'])
  t['extra']='scope escalation';task.write_text(json.dumps(t));d=cli(engine);record('live_invalid_task',engine,d['status']=='UNKNOWN')
s={'checks':len(rows),'passed':sum(r['pass'] for r in rows),'failed':[r for r in rows if not r['pass']],'static_archive_cases':len(archived),'static_archive_valid':valid,'groups':{g:sum(r['pass'] for r in rows if r['group']==g) for g in sorted({r['group'] for r in rows})},'rows':rows}
(ROOT/'ym_quantum_static_results.json').write_text(json.dumps(s,indent=2));print(json.dumps({k:v for k,v in s.items() if k!='rows'},indent=2));sys.exit(bool(s['failed']))
