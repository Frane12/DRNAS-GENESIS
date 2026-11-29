"""Budgeted research, method learning and reverified source/target transfer."""
import sqlite3,subprocess,sys,tempfile,time
from contextlib import closing
from pathlib import Path
from fractions import Fraction as R
from noether_domain import parse,parse_candidate,encode,encode_candidate
from noether_nemesis import attack
from nhc import ROOT,assess,unknown,canonical,digest,strict_json
METHODS=('shift','translations','kernel')

def context(t):
    L,_,_=parse(t)
    return f"{max(map(sum,L))}:{t['current_degree']}:{int('characteristic' in t)}"
def tables(db):
    db.execute('CREATE TABLE IF NOT EXISTS noether_methods(context TEXT, method TEXT, attempts INTEGER, successes INTEGER, PRIMARY KEY(context,method))')
    db.execute('CREATE TABLE IF NOT EXISTS noether_sources(task_hash TEXT PRIMARY KEY, task BLOB NOT NULL, updated INTEGER NOT NULL)')
def order(memory,t):
    stats={m:(0,0) for m in METHODS}
    if memory:
        try:
            with closing(memory._connect()) as db,db:
                tables(db)
                for m,a,s in db.execute('SELECT method,attempts,successes FROM noether_methods WHERE context=? LIMIT 3',(context(t),)):
                    if m in stats and type(a) is int and type(s) is int and 0<=s<=a<=10**6:stats[m]=(a,s)
        except (sqlite3.Error,ValueError,OSError,TypeError):pass
    return sorted(METHODS,key=lambda m:(-R(stats[m][1]+1,stats[m][0]+2),METHODS.index(m)))
def record(memory,t,m,success):
    if not memory:return
    try:
        with closing(memory._connect()) as db,db:
            tables(db);db.execute('INSERT INTO noether_methods VALUES (?,?,1,?) ON CONFLICT(context,method) DO UPDATE SET attempts=min(attempts+1,1000000),successes=min(successes+excluded.successes,1000000)',(context(t),m,int(success)))
    except (sqlite3.Error,ValueError,OSError,TypeError):pass

def run(t,seconds=20,budget=2000,memory=None,nemesis_seconds=1):
    deadline=time.monotonic()+seconds;trace=[]
    def left():return max(0,deadline-time.monotonic())
    def finish(r,source):
        r['noether_research']={'source':source,'trace':trace,'policy_is_evidence':False};return r
    try:L,wanted,requested=parse(t)
    except (ValueError,TypeError,KeyError,ArithmeticError):return finish(unknown('noether',t,'NOETHER_DOMAIN'),'NONE')
    def check(c):return assess('noether',t,[c],left())
    def good(r):return r['status']=='PASS' and not r.get('rejected_certificates') and not r.get('incomplete_checks') and len(r['verified_claims'])==1
    def save(r):
        if not memory or left()<.1:return
        saved=memory.remember('noether',t,r,min(left(),3));trace.append({'method':'memory_write','state':'VERIFIED' if good(saved) else 'NOT_STORED'})
        if not good(saved) or saved['verified_claims'][0]['claim']!='NOETHER_IDENTITY_CERTIFIED':return
        try:
            with closing(memory._connect()) as db,db:
                tables(db);db.execute('INSERT INTO noether_sources VALUES (?,?,?) ON CONFLICT(task_hash) DO UPDATE SET task=excluded.task,updated=excluded.updated',(digest(t),canonical(t),time.time_ns()))
        except (sqlite3.Error,OSError,ValueError,TypeError):pass
    def challenge(raw):
        if nemesis_seconds<=0 or left()<.02:return None
        try:c,n=attack(t,raw,min(nemesis_seconds,left()/5),min(64,budget))
        except (ValueError,KeyError,TypeError,ArithmeticError):return None
        trace.append({'method':'nemesis','state':'WITNESS_CANDIDATE' if c else 'NO_WITNESS_FOUND','tested':n});return c
    def search(task,method,limit):
        if limit<.05:return None
        try:
            with tempfile.TemporaryDirectory() as tmp:
                path=Path(tmp)/'task.json';path.write_bytes(canonical(task))
                p=subprocess.run([sys.executable,str(ROOT/'noether_engine.py'),str(path),'--method',method,'--budget',str(budget)],capture_output=True,timeout=limit)
                c=strict_json(p.stdout) if p.returncode==0 and len(p.stdout)<1_000_000 else None
                return c if type(c) is dict and c else None
        except (subprocess.TimeoutExpired,OSError,ValueError,TypeError,RecursionError):return None
    def assess_candidate(c):
        if c is None:return None
        if c.get('status')=='NOETHER_IDENTITY_CERTIFIED' and challenge(c['candidate']):return None
        r=check(c);return r if good(r) else None
    if requested is not None:
        c=challenge(encode_candidate(*requested))
        if c:
            r=check(c)
            if good(r):save(r);return finish(r,'NEMESIS')
    if memory and left()>.2:
        cached=memory.replay('noether',t,min(left()/4,3))
        if good(cached):return finish(cached,'EXACT_MEMORY')
    if memory and requested is None and left()>.5:
        try:
            with closing(memory._connect()) as db,db:
                tables(db);rows=db.execute('SELECT task_hash,task FROM noether_sources WHERE length(task)<=100000 ORDER BY updated DESC LIMIT 4').fetchall()
        except (sqlite3.Error,ValueError,OSError,TypeError):rows=[]
        for h,blob in rows:
            if left()<1:break
            try:
                src=strict_json(blob);parse(src)
                if h!=digest(src) or h==digest(t):continue
                sr=memory.replay('noether',src,min(left()/5,2))
                if not good(sr) or sr['verified_claims'][0]['claim']!='NOETHER_IDENTITY_CERTIFIED':continue
                raw=sr['verified_claims'][0]['certificate']['candidate'];q,_,_=parse_candidate(raw,src['current_degree'])
                if wanted is not None and wanted!=q:continue
                # First try complete old current. If no longer valid, transfer Q only.
                c={'task_sha256':digest(t),'status':'NOETHER_IDENTITY_CERTIFIED','candidate':raw}
                r=None
                try:parse_candidate(raw,t['current_degree']);r=assess_candidate(c)
                except (ValueError,TypeError,KeyError,ArithmeticError):pass
                trace.append({'method':'transfer_current','state':'VERIFIED' if r else 'REJECTED_OR_INCOMPLETE','source_sha256':h})
                if r:save(r);return finish(r,'VERIFIED_CURRENT_TRANSFER')
                restricted={**t,'characteristic':encode(q)}
                c=search(restricted,'kernel',min(left()/3,3))
                if c and c.get('task_sha256')==digest(restricted) and c.get('status')=='NOETHER_IDENTITY_CERTIFIED':
                    # Verify under BOTH actual target grammar and restricted Q (exact, not trusted).
                    q2,_,_=parse_candidate(c['candidate'],t['current_degree'])
                    if q2!=q:continue
                    c={**c,'task_sha256':digest(t)};r=assess_candidate(c)
                    trace.append({'method':'transfer_characteristic','state':'VERIFIED' if r else 'REJECTED_OR_INCOMPLETE','source_sha256':h})
                    if r:save(r);return finish(r,'VERIFIED_CHARACTERISTIC_TRANSFER')
                else:trace.append({'method':'transfer_characteristic','state':'NO_CANDIDATE_OR_TIMEOUT','source_sha256':h})
            except (ValueError,TypeError,KeyError,ArithmeticError,RecursionError):continue
    methods=('kernel',) if requested is not None else order(memory,t)
    for i,m in enumerate(methods):
        if left()<.15:break
        c=search(t,m,min(left()*.7,max(.1,left()/(len(methods)-i))))
        r=assess_candidate(c)
        trace.append({'method':m,'state':'VERIFIED' if r else 'NO_VERIFIED_CANDIDATE'})
        if requested is None:record(memory,t,m,bool(r))
        if r:save(r);return finish(r,'FRESH_PORTFOLIO')
    return finish(unknown('noether',t,'NOETHER_SEARCH_EXHAUSTED'),'NONE')
