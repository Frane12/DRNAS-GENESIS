import copy,json,random,subprocess,sys
from pathlib import Path
from nhc import assess,candidates,digest,strict_json,SUPPORTED
from run_all_research_raw import ENGINES
from nhc_verify import check
ROOT=Path(__file__).resolve().parent
rows=[]
def rec(name,ok,**extra):rows.append({'test':name,'pass':bool(ok),**extra}); print(name, bool(ok),flush=True)
def cli(e,f):
 p=subprocess.run([sys.executable,str(ROOT/'run_all.py'),e,str(f),'--seconds','15'],capture_output=True,text=True,timeout=20)
 return strict_json(p.stdout)
def gate(e,t,c):
 r=check(e,t,c);return dict(r,status="PASS" if r.get("accepted") else "UNKNOWN")
for e in sorted(SUPPORTED):
 fixture='transform' if e=='transform_portfolio' else e
 f=ROOT/('example_'+fixture+'.json');t=json.loads(f.read_text());r=cli(e,f)
 rec('live/'+e,r['status']=='PASS',claims=[c['claim'] for c in r['verified_claims']])
 if r['status']!='PASS':continue
 item=r['verified_claims'][0];c=item['certificate'];wrap=lambda x:{'method':item['verifier'],'proof':x} if e=='transform_portfolio' else x
 rec('replay/'+e,gate(e,t,wrap(c))['status']=='PASS')
 for name,z in [('hash',dict(c,task_sha256='0'*64)),('no_hash',{k:v for k,v in c.items() if k!='task_sha256'}),('empty',{})]:rec('tamper/'+e+'/'+name,gate(e,t,wrap(z))['status']=='UNKNOWN')
 rec('tamper/'+e+'/task_binding',gate(e,dict(t,tampered_input=True),wrap(c))['status']=='UNKNOWN')
 field={'transform':'claim','transform_portfolio':'claim','discovery':'claim','reasoning':'status','universal':'status','observer':'observer_norm'}[e]
 rec('tamper/'+e+'/scope',gate(e,t,wrap(dict(c,**{field:'UNSUPPORTED_GLOBAL_PHYSICAL_DISCOVERY'})))['status']=='UNKNOWN')
 key={'transform':'forward','transform_portfolio':'forward','discovery':'polynomial','reasoning':'P','universal':'P','observer':'bins'}[e]
 rec('tamper/'+e+'/proof',key in c and gate(e,t,wrap(dict(c,**{key:[]})))['status']=='UNKNOWN')
 z=dict(c,invented_conclusion='UNIVERSE PROVED NONSINGULAR');rr=gate(e,t,wrap(z));rec('injection/'+e,rr['status']=='PASS' and 'UNIVERSE PROVED NONSINGULAR' not in json.dumps(rr))
rng=random.Random(2801)
for i in range(40):
 a,b=rng.randint(1,30),rng.randint(1,30);t={'A':[[-a,0],[0,-b]]};c={'task_sha256':digest(t),'domain':'continuous','transform':'identity','status':'CERTIFIED_STABLE','method':'identity_energy','P':[['1','0'],['0','1']]}
 rec('fresh/valid/'+str(i),gate('universal',t,c)['status']=='PASS')
 u={'A':[[a,0],[0,-b]]};rec('fresh/forged/'+str(i),gate('universal',u,dict(c,task_sha256=digest(u)))['status']=='UNKNOWN')
for e in sorted(set(ENGINES)-SUPPORTED):rec('unsupported/'+e,assess(e,{},[{'status':'PASS'}],1)['status']=='UNKNOWN')
r=cli('causal',ROOT/'example_causal.json');rec('cli/unsupported',r['status']=='UNKNOWN' and not r['verified_claims'])
t=json.loads((ROOT/'example_transform.json').read_text());rec('fake_status',assess('transform',t,candidates('transform',{'status':'CERTIFIED','claim':'invented'}),1)['status']=='UNKNOWN')
rec('timeout',assess('transform',t,[{}],0)['status']=='UNKNOWN')
for s in ['{"a":1,"a":2}','{"a":NaN}','{"a":1e1000}']:
 try:strict_json(s);ok=False
 except ValueError:ok=True
 rec('json/'+s,ok)
summary={'total':len(rows),'passed':sum(x['pass'] for x in rows),'failed':sum(not x['pass'] for x in rows),'rows':rows,'seed':2801,'note':'Targeted synthetic and archived cases, not independent holdout.'}
(ROOT/'nhc_test_results.json').write_text(json.dumps(summary,indent=2));print({k:v for k,v in summary.items() if k!='rows'});print('failed:',[x for x in rows if not x['pass']]);sys.exit(int(summary['failed']!=0))
