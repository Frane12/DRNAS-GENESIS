import copy,json,random,sqlite3,subprocess,sys,tempfile
from pathlib import Path
from memory_firewall import MemoryFirewall
from nhc import digest,canonical,SUPPORTED
ROOT=Path(__file__).resolve().parent
rows=[]
def rec(name,ok):
 rows.append({'test':name,'pass':bool(ok)});print(name,bool(ok),flush=True)
def cli(e,f,db,extra=()):
 args=[sys.executable,str(ROOT/'run_all.py'),e,str(f),'--seconds','15','--memory-seconds','10','--memory',str(db)]
 return json.loads(subprocess.run(args+list(extra),capture_output=True,text=True,timeout=45).stdout)
def inject(db,e,t,blob):
 with sqlite3.connect(db) as d:d.execute('UPDATE proofs SET payload=? WHERE engine=? AND task_hash=?',(blob,e,digest(t)))
def get(db,e,t):
 with sqlite3.connect(db) as d:return d.execute('SELECT payload FROM proofs WHERE engine=? AND task_hash=?',(e,digest(t))).fetchone()[0]
def count(db):
 with sqlite3.connect(db) as d:return d.execute('SELECT count(*) FROM proofs').fetchone()[0]
def uc(t):return {'task_sha256':digest(t),'domain':'continuous','transform':'identity','status':'CERTIFIED_STABLE','P':[['1','0'],['0','1']]}
def receipt(t,c):return {'engine':'universal','status':'PASS','task_sha256':digest(t),'verified_claims':[{'verifier':'universal','certificate':c}]}
with tempfile.TemporaryDirectory() as td:
 d=Path(td); db=d/'knowledge.db';m=MemoryFirewall(db)
 for e in sorted(SUPPORTED):
  f=ROOT/('example_'+('transform' if e=='transform_portfolio' else e)+'.json');t=json.loads(f.read_text());r=cli(e,f,db)
  rec('live/store/'+e,r['status']=='PASS' and m.replay(e,t,10)['status']=='PASS')
  rr=cli(e,f,db,('--memory-only',));rec('live/restart/'+e,rr['status']=='PASS' and rr['memory']['source']=='REPLAY' and [(x['claim'],x['certificate_sha256']) for x in rr['verified_claims']]==[(x['claim'],x['certificate_sha256']) for x in r['verified_claims']])
  rec('binding/'+e,m.replay(e,dict(t,changed=True),1)['status']=='UNKNOWN')
  if rr['status']!='PASS':continue
  blob=get(db,e,t);o=json.loads(blob)
  for n,z in [('root',dict(o,claim='invented law')),('version',dict(o,version='0')),('engine',dict(o,engine='fake')),('task',dict(o,task_sha256='0'*64)),('empty',dict(o,certificates=[])),('duplicate',dict(o,certificates=o['certificates']*2))]:
   inject(db,e,t,canonical(z));rec('tamper/'+e+'/'+n,m.replay(e,t)['status']=='UNKNOWN')
  z=copy.deepcopy(o);c=z['certificates'][0];c=c['proof'] if e=='transform_portfolio' else c;c['invented_conclusion']='proved universe nonsingular';inject(db,e,t,canonical(z));rec('tamper/'+e+'/narrative',m.replay(e,t)['status']=='UNKNOWN')
  z=copy.deepcopy(o);c=z['certificates'][0];c=c['proof'] if e=='transform_portfolio' else c;c['task_sha256']='0'*64;inject(db,e,t,canonical(z));rec('tamper/'+e+'/cert_hash',m.replay(e,t)['status']=='UNKNOWN')
  inject(db,e,t,blob);rec('restore/'+e,m.replay(e,t)['status']=='PASS')
 t={'A':[[-19,0],[0,-23]]};c=uc(t);n=count(db)
 rec('fake_pass_no_proof',m.remember('universal',t,dict(receipt(t,c),verified_claims=[]))['status']=='UNKNOWN' and count(db)==n)
 rec('fake_pass_wrong_math',m.remember('universal',t,receipt(t,dict(c,P=[['-1','0'],['0','-1']])))['status']=='UNKNOWN' and count(db)==n)
 rec('unknown_not_promoted',m.remember('universal',t,dict(receipt(t,c),status='UNKNOWN'))['status']=='UNKNOWN' and count(db)==n)
 rec('history_only',m.record_attempt('universal',t,'CERTIFICATES_REJECTED') and m.replay('universal',t)['status']=='UNKNOWN' and count(db)==n)
 rec('history_free_text_rejected',not m.record_attempt('universal',t,'invented theory'))
 rec('valid_store',m.remember('universal',t,receipt(t,c))['status']=='PASS')
 blob=get(db,'universal',t);o=json.loads(blob)
 rec('no_stored_verdict',set(o)=={'version','engine','task_sha256','certificates'} and 'verified_claims' not in o)
 rec('timeout_fail_closed',m.replay('universal',t,0)['status']=='UNKNOWN')
 bad=copy.deepcopy(o);bad['certificates'].append(dict(c,P=[['-1','0'],['0','-1']]))
 inject(db,'universal',t,canonical(bad));rec('mixed_batch_reject',m.replay('universal',t)['status']=='UNKNOWN')
 inject(db,'universal',t,b'{"a":1,"a":2}');rec('duplicate_json_reject',m.replay('universal',t)['status']=='UNKNOWN')
 inject(db,'universal',t,b'x'*4000001);rec('oversized_record_reject',m.replay('universal',t)['status']=='UNKNOWN')
 inject(db,'universal',t,blob)
 u={'A':[[19,0],[0,-23]]};z=dict(o,task_sha256=digest(u),certificates=[uc(u)])
 with sqlite3.connect(db) as q:q.execute('INSERT INTO proofs VALUES (?,?,?)',('universal',digest(u),canonical(z)))
 rec('rehashed_invalid_math',m.replay('universal',u)['status']=='UNKNOWN')
 f=d/'test.json';f.write_text(json.dumps(t));badcert=d/'bad.json';badcert.write_text(json.dumps(dict(c,P=[['-1','0'],['0','-1']])))
 rec('audit_never_bypassed_by_cache',cli('universal',f,db,('--audit',str(badcert)))['status']=='UNKNOWN')
 legacy=d/'legacy.json';legacy.write_text('{"version":1,"recipes":[]}');old=legacy.read_bytes();rec('legacy_not_imported',MemoryFirewall(legacy).replay('universal',t)['status']=='UNKNOWN' and legacy.read_bytes()==old)
 rec('unsupported',m.replay('causal',{})['status']=='UNKNOWN')
 rec('corrupt_db',MemoryFirewall(d/'absent'/'x.db').replay('universal',t)['status']=='UNKNOWN')
 rng=random.Random(282)
 for i in range(12):
  a,b=rng.randrange(31,200),rng.randrange(201,400);t={'A':[[-a,0],[0,-b]]};c=uc(t)
  rec('synthetic/store/'+str(i),m.remember('universal',t,receipt(t,c))['status']=='PASS')
  rec('synthetic/replay/'+str(i),MemoryFirewall(db).replay('universal',t)['status']=='PASS')
  u={'A':[[a,0],[0,-b]]};rec('synthetic/forged/'+str(i),m.remember('universal',u,receipt(u,uc(u)))['status']=='UNKNOWN')
summary={'total':len(rows),'passed':sum(x['pass'] for x in rows),'failed':sum(not x['pass'] for x in rows),'rows':rows,'seed':282,'note':'Targeted development controls; not independent blind validation.'}
(ROOT/'memory_firewall_results.json').write_text(json.dumps(summary,indent=2));print({k:v for k,v in summary.items() if k!='rows'});sys.exit(int(summary['failed']!=0))
