"""Autonomous bounded search and source/target-reverified invariant transfer."""
import json,sqlite3,subprocess,sys,tempfile,time
from contextlib import closing
from pathlib import Path
from fractions import Fraction as Q
from invariant_domain import parse,candidate,encode,nonscalar,sym
from invariant_nemesis import attack
from nhc import ROOT,assess,unknown,canonical,digest,strict_json

METHODS={'ode':('linear','diagonal','full'),'operator':('diagonal','generator','full')}

def context(t):return (t['kind']+':'+str(t['n'])+':'+str(t.get('degree',0)))
def tables(db):
    db.execute('CREATE TABLE IF NOT EXISTS invariant_methods (context TEXT,method TEXT,attempts INTEGER,successes INTEGER,PRIMARY KEY(context,method))')
    db.execute('CREATE TABLE IF NOT EXISTS invariant_sources (task_hash TEXT PRIMARY KEY,task BLOB NOT NULL,updated INTEGER NOT NULL)')
def order(memory,t):
    methods=METHODS[t['kind']];stats={m:(0,0) for m in methods}
    if memory:
        try:
            with closing(memory._connect()) as db,db:
                tables(db)
                for m,a,s in db.execute('SELECT method,attempts,successes FROM invariant_methods WHERE context=? LIMIT 12',(context(t),)):
                    if m in stats and type(a) is int and type(s) is int and 0<=s<=a<=10**6:stats[m]=(a,s)
        except (sqlite3.Error,ValueError,OSError,TypeError):pass
    return sorted(methods,key=lambda m:(-Q(stats[m][1]+1,stats[m][0]+2),methods.index(m)))
def record(memory,t,m,success):
    if not memory:return
    try:
        with closing(memory._connect()) as db,db:
            tables(db);db.execute('INSERT INTO invariant_methods VALUES (?,?,1,?) ON CONFLICT(context,method) DO UPDATE SET attempts=min(attempts+1,1000000),successes=min(successes+excluded.successes,1000000)',(context(t),m,int(success)))
    except (sqlite3.Error,ValueError,OSError,TypeError):pass

def transfer_candidate(src,dst,raw):
    """A proposal only. Never supplies a target verdict."""
    if src['n']!=dst['n']:return None
    a=candidate(raw,src);n=src['n'];s=src['kind'];d=dst['kind']
    if s==d:out=a;method='SAME_REPRESENTATION'
    elif s=='ode':
        # Homogeneous quadratic polynomial x^T M x (cross term split in half).
        if any(sum(e)!=2 for e in a):return None
        out=[[Q(0) for _ in range(n)] for _ in range(n)]
        for e,c in a.items():
            i,j=[k for k,p in enumerate(e) for _ in range(p)]
            if i==j:out[i][i]=c
            else:out[i][j]=out[j][i]=c/2
        method='QUADRATIC_TO_OPERATOR'
    else:
        out={}
        for i in range(n):
            for j in range(i,n):
                e=tuple((k==i)+(k==j) for k in range(n));v=a[i][j]*(1 if i==j else 2)
                if v:out[e]=v
        method='OPERATOR_TO_QUADRATIC'
    raw=encode(out,d);candidate(raw,dst)
    return raw,method

def run(t,seconds=20,budget=2000,memory=None,nemesis_seconds=1):
    deadline=time.monotonic()+seconds;trace=[]
    def left():return max(0,deadline-time.monotonic())
    def finish(r,source):
        r['invariant_research']={'source':source,'trace':trace,'policy_is_evidence':False};return r
    try:model,requested=parse(t)
    except (ValueError,KeyError,TypeError,ArithmeticError):return finish(unknown('invariant',t,'INVARIANT_DOMAIN'),'NONE')
    def check(c):return assess('invariant',t,[c],left())
    def good(r):return r['status']=='PASS' and not r.get('rejected_certificates') and not r.get('incomplete_checks') and len(r['verified_claims'])==1
    def save(r):
        if not memory or left()<.1:return
        saved=memory.remember('invariant',t,r,min(left(),3));trace.append({'method':'memory_write','state':'VERIFIED' if good(saved) else 'NOT_STORED'})
        if not good(saved) or saved['verified_claims'][0]['claim']!='INVARIANT_CERTIFIED':return
        try:
            with closing(memory._connect()) as db,db:
                tables(db);db.execute('INSERT INTO invariant_sources VALUES (?,?,?) ON CONFLICT(task_hash) DO UPDATE SET task=excluded.task,updated=excluded.updated',(digest(t),canonical(t),time.time_ns()))
        except (sqlite3.Error,OSError,ValueError,TypeError):pass
    def challenge(raw):
        if nemesis_seconds<=0 or left()<=0:return None
        c,n=attack(t,raw,min(nemesis_seconds,left()/5),min(64,budget));trace.append({'method':'nemesis','state':'WITNESS_CANDIDATE' if c else 'NO_WITNESS_FOUND','tested':n});return c
    if requested is not None:
        c=challenge(encode(requested,t['kind']))
        if c:
            r=check(c)
            if good(r):save(r);return finish(r,'NEMESIS')
    if memory and left()>.1:
        cached=memory.replay('invariant',t,min(left()/4,3))
        if good(cached):return finish(cached,'EXACT_MEMORY')
    if memory and requested is None and left()>.3:
        try:
            with closing(memory._connect()) as db,db:
                tables(db);rows=db.execute('SELECT task_hash,task FROM invariant_sources WHERE length(task)<=100000 ORDER BY updated DESC LIMIT 12').fetchall()
        except (sqlite3.Error,OSError,ValueError,TypeError):rows=[]
        for h,blob in rows:
            if left()<.3:break
            try:
                src=strict_json(blob);parse(src)
                if h!=digest(src) or h==digest(t) or src['n']!=t['n']:continue
                sr=memory.replay('invariant',src,min(left()/5,2))
                if not good(sr) or sr['verified_claims'][0]['claim']!='INVARIANT_CERTIFIED':continue
                raw=sr['verified_claims'][0]['certificate']['candidate'];pair=transfer_candidate(src,t,raw)
                if not pair:continue
                a,m=pair
                if challenge(a):trace.append({'method':m,'state':'COUNTEREXAMPLE_FOUND'});continue
                r=check({'task_sha256':digest(t),'status':'INVARIANT_CERTIFIED','candidate':a})
                trace.append({'method':m,'state':'VERIFIED' if good(r) else 'REJECTED_OR_INCOMPLETE','source_sha256':h})
                if good(r):save(r);return finish(r,'VERIFIED_TRANSFER')
            except (ValueError,TypeError,KeyError,ArithmeticError,RecursionError):continue
    methods=['full'] if requested is not None else order(memory,t)
    with tempfile.TemporaryDirectory() as tmp:
        path=Path(tmp)/'task.json';path.write_bytes(canonical(t))
        for i,m in enumerate(methods):
            if left()<.15:break
            limit=min(left()*.7,max(.1,left()/(len(methods)-i)))
            try:
                p=subprocess.run([sys.executable,str(ROOT/'invariant_engine.py'),str(path),'--method',m,'--budget',str(budget)],capture_output=True,timeout=limit)
                c=strict_json(p.stdout) if p.returncode==0 and len(p.stdout)<1_000_000 else {}
            except (subprocess.TimeoutExpired,OSError,ValueError,TypeError):c={}
            if not isinstance(c,dict) or not c:
                trace.append({'method':m,'state':'NO_CANDIDATE_OR_TIMEOUT'});record(memory,t,m,False);continue
            if c.get('status')=='INVARIANT_CERTIFIED' and challenge(c['candidate']):
                trace.append({'method':m,'state':'COUNTEREXAMPLE_FOUND'});record(memory,t,m,False);continue
            r=check(c);ok=good(r);trace.append({'method':m,'state':'VERIFIED' if ok else 'REJECTED_OR_INCOMPLETE'});record(memory,t,m,ok)
            if ok:save(r);return finish(r,'FRESH_PORTFOLIO')
    return finish(unknown('invariant',t,'INVARIANT_SEARCH_EXHAUSTED'),'NONE')
