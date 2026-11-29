"""Development replay: archive models, exact certificate mutations, live CLI+memory.
Not a blind or physical experiment. No Python assert inside acceptance checks.
"""
import copy,csv,io,itertools,json,random,subprocess,sys,tempfile,zipfile
from pathlib import Path
from fractions import Fraction
from nhc import digest
from nhc_verify import check
from ym_hamiltonian import run as ham
from ym_tidal import run as tide
ROOT=Path(__file__).resolve().parent; ARCH=ROOT.parent/'research_archive'/'ym'
rows=[]
def record(group,name,ok):rows.append({'group':group,'name':name,'pass':bool(ok)})
with zipfile.ZipFile(ARCH/'DRNAS_YM130_adaptivno_istrazivanje.zip') as z:
 archive=list(csv.DictReader(io.StringIO(z.read('generated.csv').decode())))
# Test every archived polynomial shape with first parameter pair; avoid counting parameter repetitions as new shapes.
seen=set()
for row in archive:
 if row['terms'] in seen:continue
 seen.add(row['terms']);t={'terms':[[int(x) for x in v.split(':')] for v in row['terms'].strip(';').split(';')],'k':str(Fraction(row['k'])),'omega':str(Fraction(row['w']))};c=ham(t)
 record('ham_exact',row['id'],check('ym_hamiltonian',t,c).get('accepted') is True)
 f=copy.deepcopy(c);f['field'][2][0][0]=str(Fraction(f['field'][2][0][0])+1)
 record('ham_forged_field',row['id'],check('ym_hamiltonian',t,f)=={'accepted':False})
 f=copy.deepcopy(c);f['lie']=[['1',[0,0,0,0]]]
 record('ham_forged_lie',row['id'],check('ym_hamiltonian',t,f)=={'accepted':False})
 f=copy.deepcopy(c);f['field'][0].append(['new physics',[0,0,0,0]])
 record('ham_injection',row['id'],check('ym_hamiltonian',t,f)=={'accepted':False})
for i in range(-24,41):
 t={'bound':str(Fraction(i,128))};c=tide(t);want='TIDAL_BOUND_VALID' if i>=12 else 'TIDAL_BOUND_COUNTEREXAMPLE';v=check('ym_tidal',t,c)
 record('tidal_exact',str(i),v.get('accepted') is True and v.get('claim')==want)
 for field,value in [('maximum_squared','1/2'),('witness_squared',['1','0','0']),('gap','0' if i!=12 else '1'),('status','TIDAL_BOUND_VALID' if i<12 else 'TIDAL_BOUND_COUNTEREXAMPLE')]:
  f=copy.deepcopy(c);f[field]=value;record('tidal_forgery',f'{i}:{field}',check('ym_tidal',t,f)=={'accepted':False})
 f=copy.deepcopy(c);f['witness_squared'][1]={'claim':'proved physical theory'};record('tidal_injection',str(i),check('ym_tidal',t,f)=={'accepted':False})
with tempfile.TemporaryDirectory() as tmp:
 p=Path(tmp);db=p/'proofs.db';task=p/'task.json';cert=p/'cert.json'
 def cli(engine,args=[]):
  proc=subprocess.run([sys.executable,str(ROOT/'run_all.py'),engine,str(task),'--seconds','8',*args],capture_output=True,text=True,timeout=20)
  return json.loads(proc.stdout)
 for engine,t in [('ym_hamiltonian',{'terms':[[2,0,1],[0,3,-1]],'k':'1/3','omega':'3/2'}),('ym_tidal',{'bound':'1/16'})]:
  task.write_text(json.dumps(t));a=cli(engine,['--memory',str(db)]);record('live_write',engine,a['status']=='PASS' and a.get('memory',{}).get('write')=='VERIFIED')
  b=cli(engine,['--memory',str(db),'--memory-only']);record('live_replay',engine,b['status']=='PASS' and a['verified_claims']==b['verified_claims'])
  c=copy.deepcopy(a['verified_claims'][0]['certificate']);c['fabricated_claim']='new physics';cert.write_text(json.dumps(c));d=cli(engine,['--audit',str(cert)]);record('live_injection',engine,d['status']=='UNKNOWN' and not d['verified_claims'])
  import sqlite3
  with sqlite3.connect(db) as con:
   stored=json.loads(con.execute('SELECT payload FROM proofs WHERE engine=?',(engine,)).fetchone()[0]);stored['certificates'][0]['fabricated_claim']='new physics';con.execute('UPDATE proofs SET payload=? WHERE engine=?',(json.dumps(stored),engine))
  d=cli(engine,['--memory',str(db),'--memory-only']);record('live_memory_forgery',engine,d['status']=='UNKNOWN' and not d['verified_claims'])
  t2=copy.deepcopy(t);t2['extra']='scope escalation';task.write_text(json.dumps(t2));d=cli(engine);record('live_invalid_task',engine,d['status']=='UNKNOWN')
summary={'checks':len(rows),'passed':sum(r['pass'] for r in rows),'failed':[r for r in rows if not r['pass']],'archive_shapes':len(seen),'archive_rows':len(archive),'groups':{g:sum(r['pass'] for r in rows if r['group']==g) for g in sorted({r['group'] for r in rows})},'rows':rows}
(ROOT/'ym_bridge_results.json').write_text(json.dumps(summary,indent=2));print(json.dumps({k:v for k,v in summary.items() if k!='rows'},indent=2));sys.exit(bool(summary['failed']))
