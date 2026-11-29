import csv,zipfile,io,json,subprocess,sys,tempfile,copy,random
from pathlib import Path
from fractions import Fraction as Q
from nhc import digest
from nhc_verify import check
from ym_dimension import run
from nemesis import challenge
ROOT=Path(__file__).resolve().parent
rows=[]
def rec(name,ok):rows.append({'test':name,'pass':bool(ok)})
def cli(engine,t,db,extra=()):
 p=Path(db).with_suffix('.json');p.write_text(json.dumps(t));r=subprocess.run([sys.executable,str(ROOT/'run_all.py'),engine,str(p),'--seconds','8','--memory',str(db),*extra],capture_output=True,text=True,timeout=35);return json.loads(r.stdout)
with zipfile.ZipFile(ROOT.parent/'research_archive/ym/DRNAS_YM127_univerzalna_jezgra.zip') as z:
 def table(n):return list(csv.DictReader(io.StringIO(z.read(n).decode()),delimiter='\t'))
 dims={r['id']:[int(r[k]) for k in 'MLTIKNJ'] for r in table('objects.tsv')}
 for name in ['definitions.tsv','derived.tsv']:
  for r in table(name):
   fs=[[a.split('^')[0],int(a.split('^')[1])] for a in r['formula'].split('*')]
   t={'dimensions':{k:dims[k] for k,e in fs},'factors':fs,'expected':list(map(int,r['dimension'].split(',')))}
   c=run(t);v=check('ym_dimension',t,c)
   rec(name+'/'+r['id'],v.get('accepted') is True and v['claim']=='DIMENSION_MATCH')
   bad=copy.deepcopy(c);bad['vector'][0]+=1
   rec('mutate/'+name+'/'+r['id'],check('ym_dimension',t,bad)=={'accepted':False})
   bad=copy.deepcopy(c);bad['status']='DIMENSION_MISMATCH'
   rec('claim/'+name+'/'+r['id'],check('ym_dimension',t,bad)=={'accepted':False})
   if r['id']=='G4':sample=t
rng=random.Random(290)
for i in range(32):
 # Narrow negative interval around an odd dyadic center, not at endpoints or midpoint.
 center=Q(rng.choice([1,3,5,7,9,11,13,15]),16);epsilon=Q(1,4096)
 t={'kind':'nonnegative','n':1,'polynomial':[['1',[2]],[str(-2*center),[1]],[str(center**2-epsilon),[0]]],'box':[['0','1']]}
 c,state,k=challenge('reasoning',t,1,4096)
 rec('nemesis/witness/'+str(i),c is not None and check('reasoning',t,c).get('claim')=='CERTIFIED_COUNTEREXAMPLE')
 if c:
  bad=copy.deepcopy(c);bad['proof']['point']=['1'];rec('nemesis/forged/'+str(i),check('reasoning',t,bad)=={'accepted':False})
positive={'kind':'nonnegative','n':1,'polynomial':[['1',[2]],['1',[0]]],'box':[['0','1']]}
rec('nemesis/no_false_proof',challenge('reasoning',positive,1,4096)[0] is None)
rec('nemesis/budget',challenge('reasoning',positive,1,1)[1]=='BUDGET_EXHAUSTED')
with tempfile.TemporaryDirectory() as td:
 db=Path(td)/'m.db';r=cli('ym_dimension',sample,db);rec('live/ym',r['status']=='PASS' and r['verified_claims'][0]['claim']=='DIMENSION_MATCH' and r['memory']['write']=='VERIFIED')
 r=cli('ym_dimension',sample,db,('--memory-only',));rec('live/replay',r['status']=='PASS' and r['memory']['source']=='REPLAY')
 mismatch=copy.deepcopy(sample);mismatch['expected'][0]+=1;r=cli('ym_dimension',mismatch,db);rec('live/mismatch',r['status']=='PASS' and r['verified_claims'][0]['claim']=='DIMENSION_MISMATCH')
 t={'kind':'nonnegative','n':1,'polynomial':[['1',[2]],['-1/2',[1]],['63/1024',[0]]],'box':[['0','1']]};r=cli('reasoning',t,db);rec('live/nemesis',r['status']=='PASS' and r['nemesis']['state']=='VERIFIED_COUNTEREXAMPLE' and r['verified_claims'][0]['claim']=='CERTIFIED_COUNTEREXAMPLE')
 r=cli('reasoning',positive,db);rec('live/positive',r['status']=='PASS' and r['verified_claims'][0]['claim']=='CERTIFIED_NONNEGATIVE')
summary={'total':len(rows),'passed':sum(x['pass'] for x in rows),'failed':sum(not x['pass'] for x in rows),'rows':rows,'note':'Development replay of actual YM127 archive; math dimensions conditional on seed data; not independent empirical verification.'}
(ROOT/'ym_nemesis_results.json').write_text(json.dumps(summary,indent=2));print({k:v for k,v in summary.items() if k!='rows'});print([r for r in rows if not r['pass']][:20]);sys.exit(int(summary['failed']!=0))
