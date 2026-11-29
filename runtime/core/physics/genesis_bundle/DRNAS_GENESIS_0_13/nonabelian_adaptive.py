"""Bounded search portfolio and fresh NHC verification on every publication."""
import sqlite3,subprocess,sys,tempfile,time
from contextlib import closing
from pathlib import Path
from fractions import Fraction as Q
from nonabelian_domain import parse,vector
from nonabelian_engine import witness
from nhc import ROOT,assess,unknown,canonical,strict_json,digest
METHODS=('derivative','full')

def context(t,g):return t['group']+(':family' if g is None else ':zero' if not g else ':interacting')
def order(memory,ctx):
    a={m:(0,0) for m in METHODS}
    if memory:
        try:
            with closing(memory._connect()) as db,db:
                db.execute('CREATE TABLE IF NOT EXISTS nonabelian_policy (context TEXT,method TEXT,attempts INTEGER,successes INTEGER,PRIMARY KEY(context,method))')
                for m,n,s in db.execute('SELECT method,attempts,successes FROM nonabelian_policy WHERE context=?',(ctx,)):
                    if m in a and type(n) is int and type(s) is int and 0<=s<=n<=10**6:a[m]=(n,s)
        except (sqlite3.Error,ValueError,OSError,TypeError):pass
    return sorted(METHODS,key=lambda m:(-Q(a[m][1]+1,a[m][0]+2),METHODS.index(m)))
def record(memory,ctx,m,success):
    if memory:
        try:
            with closing(memory._connect()) as db,db:
                db.execute('INSERT INTO nonabelian_policy VALUES (?,?,1,?) ON CONFLICT(context,method) DO UPDATE SET attempts=min(attempts+1,1000000),successes=min(successes+excluded.successes,1000000)',(ctx,m,int(success)))
        except (sqlite3.Error,ValueError,OSError,TypeError):pass

def run(t,seconds=20,budget=2000,memory=None,nemesis_seconds=1):
    deadline=time.monotonic()+seconds;trace=[]
    def left():return max(0,deadline-time.monotonic())
    def finish(r,source):
        r['nonabelian_research']={'source':source,'trace':trace,'policy_is_evidence':False};return r
    def good(r):return bool(r and r['status']=='PASS' and len(r['verified_claims'])==1 and not r.get('rejected_certificates') and not r.get('incomplete_checks'))
    def verify(c):return assess('nonabelian',t,[c],left())
    def save(r):
        if memory and left()>.1:
            z=memory.remember('nonabelian',t,r,min(left(),4));trace.append({'method':'memory_write','state':'VERIFIED' if good(z) else 'NOT_STORED'})
    try:n,g,f,a=parse(t)
    except (ValueError,TypeError,KeyError,ArithmeticError):return finish(unknown('nonabelian',t,'INVALID_NONABELIAN_TASK'),'NONE')
    ctx=context(t,g)
    if memory and left()>.1:
        cached=memory.replay('nonabelian',t,min(left()/3,4))
        if good(cached):return finish(cached,'EXACT_MEMORY')
    # A separate seeded point search may find an explicit counterexample before synthesis.
    # Each iteration is short on this bounded grammar; audit is always exact.
    def attack(f,a):
        if nemesis_seconds<=0 or left()<=.1:return None,0
        stop=time.monotonic()+min(nemesis_seconds,left()/5);tested=0
        for k in range(min(8,budget)):
            if time.monotonic()>=stop:break
            w,count=witness(t,f,a,1,seed=35199+k);tested+=count
            if w:return w,tested
        return None,tested
    if f is not None:
        w,count=attack(f,a);trace.append({'method':'nemesis','tested':count,'state':'WITNESS_CANDIDATE' if w else 'NO_WITNESS_FOUND'})
        if w:
            r=verify({'task_sha256':digest(t),'status':'YM_PAIR_REFUTED','tensor':list(map(str,f)),'action':list(map(str,a)),'witness':w})
            if good(r):save(r);return finish(r,'NEMESIS')
    for m in (('full',) if f is not None else order(memory,ctx)):
        if left()<.05:break
        c=None
        try:
            with tempfile.TemporaryDirectory() as tmp:
                p=Path(tmp)/'task.json';p.write_bytes(canonical(t))
                proc=subprocess.run([sys.executable,str(ROOT/'nonabelian_engine.py'),str(p),'--method',m,'--budget',str(budget)],capture_output=True,timeout=left()*.7)
                c=strict_json(proc.stdout) if not proc.returncode and len(proc.stdout)<1_000_000 else None
        except (subprocess.TimeoutExpired,OSError,ValueError,TypeError,RecursionError):pass
        if c and c.get('status')=='YM_PAIR_CERTIFIED':
            w,count=attack(vector(c['tensor'],3),vector(c['action'],6));trace.append({'method':'nemesis','tested':count,'state':'WITNESS_CANDIDATE' if w else 'NO_WITNESS_FOUND'})
            if w:c=None
        if c and c.get('status')=='YM_FAMILY_CERTIFIED' and nemesis_seconds>0 and left()>.1:
            # Adversarial points not used for interpolation; exact polynomial audit remains mandatory.
            tested=0;bad=False
            for v in (Q(2,3),Q(-5,4)):
                if left()<.1:break
                def evaluate(rows):return [sum(x*v**i for i,x in enumerate(vector(row,3))) for row in rows]
                w,count=witness({**t,'mode':'synthesize','coupling':str(v)},evaluate(c['tensor_family']),evaluate(c['action_family']),2,seed=35211)
                tested+=count
                if w:bad=True;break
            trace.append({'method':'nemesis_family','tested':tested,'state':'WITNESS_CANDIDATE' if bad else 'NO_WITNESS_FOUND'})
            if bad:c=None
        r=verify(c) if c and c.get('status') in ('YM_PAIR_CERTIFIED','YM_PAIR_REFUTED','YM_FAMILY_CERTIFIED') else None
        success=good(r);record(memory,ctx,m,success)
        trace.append({'method':m,'state':'VERIFIED' if success else 'NO_VERIFIED_RESULT'})
        if success:save(r);return finish(r,'SEARCH')
    return finish(unknown('nonabelian',t,'NO_VERIFIED_CERTIFICATE'),'NONE')
