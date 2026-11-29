"""Adaptive bounded portfolio. Experience is not evidence. Reverified exact memory only."""
import sqlite3,subprocess,sys,tempfile,time
from contextlib import closing
from pathlib import Path
from gauge_domain import parse
from gauge_nemesis import attack
from nhc import ROOT,assess,unknown,canonical,strict_json
from fractions import Fraction as R
METHODS=('restricted','full')

def context(t):return t['family']+':'+t['mode']
def stats(memory,t):
    a={m:(0,0) for m in METHODS}
    if memory:
        try:
            with closing(memory._connect()) as db,db:
                db.execute('CREATE TABLE IF NOT EXISTS gauge_policy (context TEXT,method TEXT,attempts INTEGER,successes INTEGER,PRIMARY KEY(context,method))')
                for m,n,s in db.execute('SELECT method,attempts,successes FROM gauge_policy WHERE context=?',(context(t),)):
                    if m in a and type(n) is int and type(s) is int and 0<=s<=n<=10**6:a[m]=(n,s)
        except (sqlite3.Error,ValueError,OSError,TypeError):pass
    return sorted(METHODS,key=lambda m:(-R(a[m][1]+1,a[m][0]+2),METHODS.index(m)))
def record(memory,t,m,success):
    if memory:
        try:
            with closing(memory._connect()) as db,db:
                db.execute('INSERT INTO gauge_policy VALUES (?,?,1,?) ON CONFLICT(context,method) DO UPDATE SET attempts=min(attempts+1,1000000),successes=min(successes+excluded.successes,1000000)',(context(t),m,int(success)))
        except (sqlite3.Error,ValueError,OSError,TypeError):pass

def run(t,seconds=20,budget=2000,memory=None,nemesis_seconds=1):
    deadline=time.monotonic()+seconds;trace=[]
    def left():return max(0,deadline-time.monotonic())
    def finish(r,source):
        r['gauge_research']={'source':source,'trace':trace,'policy_is_evidence':False};return r
    def good(r):return r['status']=='PASS' and len(r['verified_claims'])==1 and not r.get('rejected_certificates') and not r.get('incomplete_checks')
    def verify(c):return assess('gauge',t,[c],left())
    def save(r):
        if memory and left()>.1:
            z=memory.remember('gauge',t,r,min(left(),3));trace.append({'method':'memory_write','state':'VERIFIED' if good(z) else 'NOT_STORED'})
    try:parse(t)
    except (ValueError,TypeError,KeyError,ArithmeticError):return finish(unknown('gauge',t,'GAUGE_DOMAIN'),'NONE')
    if memory and left()>.1:
        cached=memory.replay('gauge',t,min(left()/3,3))
        if good(cached):return finish(cached,'EXACT_MEMORY')
    if t['mode']=='check' and nemesis_seconds>0 and left()>.1:
        c,n=attack(t,limit=min(32,budget),seconds=min(nemesis_seconds,left()/5));trace.append({'method':'nemesis','tested':n,'state':'WITNESS_CANDIDATE' if c else 'NO_WITNESS_FOUND'})
        if c:
            r=verify(c)
            if good(r):save(r);return finish(r,'NEMESIS')
    for m in (('full',) if t['mode']=='check' else stats(memory,t)):
        if left()<.05:break
        c=None
        try:
            with tempfile.TemporaryDirectory() as tmp:
                p=Path(tmp)/'task.json';p.write_bytes(canonical(t))
                proc=subprocess.run([sys.executable,str(ROOT/'gauge_engine.py'),str(p),'--method',m,'--budget',str(budget)],capture_output=True,timeout=left()*.8)
                c=strict_json(proc.stdout) if not proc.returncode and len(proc.stdout)<1_000_000 else None
        except (subprocess.TimeoutExpired,OSError,ValueError,TypeError,RecursionError):pass
        if c and nemesis_seconds>0 and left()>.1:
            w,n=attack(t,c,limit=min(16,budget),seconds=min(nemesis_seconds,left()/5));trace.append({'method':'nemesis','tested':n,'state':'WITNESS_CANDIDATE' if w else 'NO_WITNESS_FOUND'})
            if w:c=None
        r=verify(c) if c else None;success=bool(r and good(r));record(memory,t,m,success)
        trace.append({'method':m,'state':'VERIFIED' if success else 'NO_VERIFIED_RESULT'})
        if success:save(r);return finish(r,'SEARCH')
    return finish(unknown('gauge',t,'NO_VERIFIED_CERTIFICATE'),'NONE')
