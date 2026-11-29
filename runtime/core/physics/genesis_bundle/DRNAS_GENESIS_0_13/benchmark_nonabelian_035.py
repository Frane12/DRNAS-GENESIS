"""Reproducible development checks, split into group/phase to limit runtime."""
import argparse,copy,json,subprocess,sys,tempfile,time,sqlite3
from pathlib import Path
from collections import Counter
from fractions import Fraction as Q
from nhc import digest,canonical,strict_json
from nhc_verify import check
from nonabelian_engine import generate,witness
ROOT=Path(__file__).resolve().parent
rows=[];examples={}
def test(kind,name,ok,**data):
    rows.append({'category':kind,'name':name,'ok':bool(ok),**data})
    if not ok:print('FAIL',kind,name,flush=True)
def accepted(t,c):return check('nonabelian',t,c).get('accepted') is True
def bump(s):return str(Q(s)+1)
def newtask(group,dim,g=None):return {'group':group,'dimension':dim,**({'mode':'family'} if g is None else {'mode':'synthesize','coupling':str(g)})}
def expected(g):return list(map(str,[1,-1,g])),list(map(str,[Q(1,2),-1,Q(1,2),g,-g,g*g/2]))
def direct(group):
    for g in map(Q,('0','2/3','-5/4','3')):
      for dim in (2,4):
        t=newtask(group,dim,g);name=f'{group}/{dim}/{g}';start=time.monotonic();c=generate(t)
        f,a=expected(g);test('fixed_synthesis',name,c is not None and accepted(t,c) and c['tensor']==f and c['action']==a and c['ranks']==[2,5],seconds=time.monotonic()-start)
        if c is None:continue
        if g==Q(2,3) and dim==4:examples[name]={'task':t,'certificate':c}
        for key in ('tensor','action'):
          for i in range(len(c[key])):
            bad=copy.deepcopy(c);bad[key][i]=bump(bad[key][i]);test('certificate_mutation',f'{name}/{key}/{i}',not accepted(t,bad))
            b={**t,'mode':'check','tensor':bad['tensor'],'action':bad['action']}
            w,n=witness(b,list(map(Q,b['tensor'])),list(map(Q,b['action'])),limit=8,seed=35250+i)
            cert={'task_sha256':digest(b),'status':'YM_PAIR_REFUTED','tensor':b['tensor'],'action':b['action'],'witness':w}
            test('nemesis',f'{name}/{key}/{i}',bool(w and accepted(b,cert)),tested_points=n)
            if w:
                forged=copy.deepcopy(cert);forged['witness']['value']=bump(forged['witness']['value']);test('witness_mutation',f'{name}/{key}/{i}',not accepted(b,forged))
        for key,value in [('ranks',[2,4]),('task_sha256','0'*64),('assertion','mass gap proved'),('ranks',[True,5])]:
            bad=copy.deepcopy(c);bad[key]=value;test('schema_binding',f'{name}/{key}/{value}',not accepted(t,bad))
        b={**t,'mode':'check','tensor':f,'action':a};c2=generate(b);test('valid_check',name,c2 is not None and accepted(b,c2) and c2['status']=='YM_PAIR_CERTIFIED')
        test('wrong_task',name,not accepted({**t,'dimension':6-dim},c))
      print('finished',group,g,flush=True)
    for dim in (2,4):
        t=newtask(group,dim);name=f'{group}/{dim}/symbolic';c=generate(t)
        test('symbolic_family',name,c is not None and accepted(t,c));examples[name]={'task':t,'certificate':c}
        if c is None:continue
        for key in ('tensor_family','action_family'):
            for i in range(len(c[key])):
                for j in range(3):
                    bad=copy.deepcopy(c);bad[key][i][j]=bump(bad[key][i][j]);test('family_mutation',f'{name}/{key}/{i}/{j}',not accepted(t,bad))
        for key,value in [('tensor_family',[['1','0','0']]),('action_family',[]),('claim','mass gap'),('task_sha256','0'*64)]:
            bad=copy.deepcopy(c);bad[key]=value;test('family_schema_binding',f'{name}/{key}',not accepted(t,bad))
        for g in map(Q,('7/11','-9/7','11')):
            def ev(a):return [str(sum(Q(x)*g**i for i,x in enumerate(row))) for row in a]
            b={**t,'mode':'check','coupling':str(g),'tensor':ev(c['tensor_family']),'action':ev(c['action_family'])};v=generate(b)
            test('family_specialization',f'{name}/{g}',v is not None and v['status']=='YM_PAIR_CERTIFIED' and accepted(b,v))
    for task in ({'group':'SU4','dimension':4,'mode':'family'}, {'group':group,'dimension':3,'mode':'family'}, {'group':group,'dimension':4,'mode':'family','coupling':'1'}, {'group':group,'dimension':4,'mode':'synthesize','coupling':0.1}):
        try:generate(task);ok=False
        except (ValueError,TypeError,ArithmeticError):ok=True
        test('invalid_task',str(task),ok)

def integration(group):
  with tempfile.TemporaryDirectory() as d:
    p=Path(d);taskfile=p/'task.json';certfile=p/'cert.json';db=p/'memory.sqlite'
    def run(t,mem=None,extra=()):
        taskfile.write_bytes(canonical(t));args=[sys.executable,str(ROOT/'run_all.py'),'nonabelian',str(taskfile),'--seconds','24','--memory-seconds','10']
        if mem:args+=['--memory',str(mem)]
        args+=list(extra);start=time.monotonic();proc=subprocess.run(args,capture_output=True,timeout=30);wall=time.monotonic()-start
        try:r=strict_json(proc.stdout)
        except Exception:r={'status':'INVALID_OUTPUT','stderr':proc.stderr.decode(errors='replace')[:400]}
        return r,wall
    def passed(r,claim):return r.get('status')=='PASS' and len(r.get('verified_claims',[]))==1 and r['verified_claims'][0]['claim']==claim
    def attempts(r):return sum(x['method'] in ('derivative','full') for x in r.get('nonabelian_research',{}).get('trace',[]))
    train=newtask(group,4,Q(2,3));r,w=run(train,db);test('dispatcher',group+'/train',passed(r,'YM_PAIR_CERTIFIED'),seconds=w,trace=r.get('nonabelian_research'))
    if not passed(r,'YM_PAIR_CERTIFIED'):return
    c=r['verified_claims'][0]['certificate'];certfile.write_bytes(canonical(c));z,w=run(train,None,('--audit',str(certfile)));test('dispatcher_audit',group,passed(z,'YM_PAIR_CERTIFIED'),seconds=w)
    z,w=run(train,db,('--memory-only',));test('memory_replay',group,passed(z,'YM_PAIR_CERTIFIED'),seconds=w)
    for g in (Q(-3,7),Q(5,8)):
        t=newtask(group,4,g);cold,wc=run(t);warm,ww=run(t,db)
        test('paired_cold',f'{group}/{g}',passed(cold,'YM_PAIR_CERTIFIED'),attempts=attempts(cold),seconds=wc,trace=cold.get('nonabelian_research'))
        test('paired_warm',f'{group}/{g}',passed(warm,'YM_PAIR_CERTIFIED') and warm['nonabelian_research']['source']=='SEARCH',attempts=attempts(warm),seconds=ww,trace=warm.get('nonabelian_research'))
    t=newtask(group,4);z,w=run(t,db);test('dispatcher_family',group,passed(z,'YM_FAMILY_CERTIFIED'),seconds=w,trace=z.get('nonabelian_research'));examples[group+'_family_dispatch']=z
    zz,w=run(t,db,('--memory-only',));test('memory_family',group,passed(zz,'YM_FAMILY_CERTIFIED'),seconds=w)
    f,a=expected(Q(2,3));a[-1]='0';t={**train,'mode':'check','tensor':f,'action':a};z,w=run(t,db);test('dispatcher_nemesis',group,passed(z,'YM_PAIR_REFUTED') and z.get('nonabelian_research',{}).get('source')=='NEMESIS',seconds=w);examples[group+'_refutation']=z
    with sqlite3.connect(db) as con:
        raw=con.execute('SELECT payload FROM proofs WHERE engine=? AND task_hash=?',('nonabelian',digest(train))).fetchone()[0];v=strict_json(raw);v['certificates'][0]['tensor'][2]='999';con.execute('UPDATE proofs SET payload=? WHERE engine=? AND task_hash=?',(canonical(v),'nonabelian',digest(train)))
    z,w=run(train,db,('--memory-only',));test('memory_tamper',group,z.get('status')=='UNKNOWN' and not z.get('verified_claims'),seconds=w)
    z,w=run(newtask(group,2,Q(2,3)),db,('--memory-only',));test('memory_binding',group,z.get('status')=='UNKNOWN' and not z.get('verified_claims'),seconds=w)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('part',choices=('direct','integration'));p.add_argument('group',choices=('SU2','SU3'));a=p.parse_args();start=time.monotonic()
    (direct if a.part=='direct' else integration)(a.group)
    sums={k:{'passed':sum(x['ok'] for x in rows if x['category']==k),'total':v} for k,v in Counter(x['category'] for x in rows).items()}
    r={'part':a.part,'group':a.group,'passed':sum(x['ok'] for x in rows),'total':len(rows),'seconds':time.monotonic()-start,'categories':sums,'examples':examples,'rows':rows}
    (ROOT/f'nonabelian_035_results_{a.part}_{a.group}.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps({k:v for k,v in r.items() if k not in ('rows','examples')},indent=2),flush=True);raise SystemExit(0 if r['passed']==r['total'] else 1)
