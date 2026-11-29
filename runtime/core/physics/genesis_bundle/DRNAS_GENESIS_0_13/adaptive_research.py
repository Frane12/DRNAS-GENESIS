"""Bounded adaptive portfolio, with exact affine transfer and reverified memory.
Policy statistics are untrusted hints, never evidence. No claims from raw YM archives.
"""
import itertools,math,subprocess,sys,tempfile,time,sqlite3
from fractions import Fraction as Q
from contextlib import closing
from pathlib import Path
from nhc import ROOT,canonical,digest,strict_json,assess,unknown
from nemesis import challenge

METHODS=('even','bernstein','quadratic_sos','factor_split')
CONTEXTS=('quadratic','higher')


def normalize(t):
    # Bound the domain. Independent checker expands the polynomial separately.
    if type(t) is not dict or set(t)!={'kind','n','polynomial','box'} or t['kind']!='nonnegative':raise ValueError('task schema')
    n=t['n']
    if type(n) is not int or not 1<=n<=3:raise ValueError('dimension')
    def rat(x):
        if type(x) not in (str,int) or len(str(x))>80:raise ValueError('rational')
        return Q(x)
    if type(t['box']) is not list or len(t['box'])!=n:raise ValueError('box')
    b=[]
    for row in t['box']:
        if type(row) is not list or len(row)!=2:raise ValueError('box row')
        l,h=map(rat,row)
        if l>=h:raise ValueError('box order')
        b.append((l,h))
    if type(t['polynomial']) is not list or len(t['polynomial'])>128:raise ValueError('terms')
    # Horner-like sparse multiplication, not the auditor's binomial expansion.
    result={};zero=(0,)*n
    for row in t['polynomial']:
        if type(row) is not list or len(row)!=2:raise ValueError('term')
        c,e=row
        if type(e) is not list or len(e)!=n or any(type(j) is not int or j<0 for j in e) or sum(e)>8:raise ValueError('exponent')
        part={zero:rat(c)}
        for i,k in enumerate(e):
            l,h=b[i]
            for _ in range(k):
                nxt={}
                for ex,v in part.items():
                    nxt[ex]=nxt.get(ex,Q(0))+l*v
                    ep=tuple(a+(j==i) for j,a in enumerate(ex))
                    nxt[ep]=nxt.get(ep,Q(0))+(h-l)*v
                part=nxt
        for ex,v in part.items():result[ex]=result.get(ex,Q(0))+v
    result={e:c for e,c in result.items() if c}
    m=max(map(abs,result.values()),default=Q(1))
    terms=[[str(c/m),list(e)] for e,c in sorted(result.items())]
    # The original engine has finite input limits: keep canonical tasks inside them.
    if len(terms)>128 or any(len(row[0])>80 for row in terms):raise ValueError('normalized domain exceeds bounded grammar')
    return {'kind':'nonnegative','n':n,'polynomial':terms,'box':[['0','1'] for _ in b]},b


class Policy:
    def __init__(self,memory):self.memory=memory;self.stats={}
    def get(self,context):
        out={m:(0,0) for m in METHODS}
        if self.memory:
            try:
                with closing(self.memory._connect()) as db, db:
                    self.table(db)
                    rows=db.execute('SELECT method,attempts,successes FROM adaptive_methods WHERE context=? LIMIT 16',(context,)).fetchall()
                for m,a,s in rows:
                    if m in METHODS and type(a) is int and type(s) is int and 0<=s<=a<=10**6:out[m]=(a,s)
            except (sqlite3.Error,OSError,ValueError,TypeError):pass
        else:out.update(self.stats.get(context,{}))
        return out
    @staticmethod
    def table(db):db.execute('CREATE TABLE IF NOT EXISTS adaptive_methods (context TEXT, method TEXT, attempts INTEGER, successes INTEGER, PRIMARY KEY(context,method))')
    def record(self,context,method,success):
        if context not in CONTEXTS or method not in METHODS or type(success) is not bool:return
        if self.memory:
            try:
                with closing(self.memory._connect()) as db, db:
                    self.table(db)
                    db.execute('INSERT INTO adaptive_methods VALUES (?,?,1,?) ON CONFLICT(context,method) DO UPDATE SET attempts=min(attempts+1,1000000),successes=min(successes+excluded.successes,1000000)',(context,method,int(success)))
            except (sqlite3.Error,OSError,ValueError,TypeError):pass
        else:
            a,s=self.stats.setdefault(context,{}).get(method,(0,0));self.stats[context][method]=(a+1,s+int(success))
    def order(self,context):
        stats=self.get(context);allowed=[m for m in METHODS if context=='quadratic' or m!='quadratic_sos']
        # Beta(1,1) smoothing; no numeric result can create a theorem.
        return sorted(allowed,key=lambda m:(-Q(stats[m][1]+1,stats[m][0]+2),METHODS.index(m)))


def run(t,seconds=20,budget=2000,memory=None,nemesis_seconds=1):
    deadline=time.monotonic()+seconds;trace=[];policy=Policy(memory)
    def left():return max(0,deadline-time.monotonic())
    def finish(r,source):
        r['adaptive']={'source':source,'trace':trace,'policy_is_evidence':False}
        return r
    try: nt,b=normalize(t)
    except (ValueError,TypeError,KeyError,ArithmeticError,OverflowError):return finish(unknown('reasoning',t,'ADAPTIVE_DOMAIN'),'NONE')
    context='quadratic' if max((sum(e) for _,e in nt['polynomial']),default=0)<=2 else 'higher'
    order=policy.order(context)
    # NEMESIS attacks even a potential memory hit; absence of a witness is not proof.
    if nemesis_seconds>0 and left()>0:
        w,state,count=challenge('reasoning',t,min(nemesis_seconds,left()/5),min(32,budget));trace.append({'method':'nemesis','state':state,'tested_points':count})
        if w:
            r=assess('reasoning',t,[w],left())
            if r['status']=='PASS':
                if memory and left()>.2:
                    # Carry a proved counterexample through the same positive affine map.
                    pt=[str((Q(x)-l)/(h-l)) for x,(l,h) in zip(w['proof']['point'],b)]
                    nc={'task_sha256':digest(nt),'status':'CERTIFIED_COUNTEREXAMPLE','proof':{'op':'witness','point':pt}}
                    nr=assess('reasoning',nt,[nc],min(left()/2,3))
                    if nr['status']=='PASS':
                        saved=memory.remember('reasoning',nt,nr,min(left()/2,3))
                        trace.append({'method':'normalized_memory','state':'STORED' if saved['status']=='PASS' else 'NOT_STORED'})
                return finish(r,'NEMESIS')
            trace.append({'method':'nemesis','state':'UNVERIFIED'})
    def transfer(receipt):
        if receipt.get('status')!='PASS' or receipt.get('rejected_certificates') or receipt.get('incomplete_checks'):return None
        claims=receipt['verified_claims']
        if len(claims)!=1:return None
        c=claims[0]['certificate'];proof=c['proof'];status=c['status']
        if status=='CERTIFIED_COUNTEREXAMPLE':
            pt=[str(l+(h-l)*Q(x)) for x,(l,h) in zip(proof['point'],b)]
            p={'op':'witness','point':pt}
        elif status=='CERTIFIED_NONNEGATIVE':
            if proof['op']=='affine_transfer':proof=proof['proof']  # normalized domain is idempotent
            p={'op':'affine_transfer','proof':proof}
        else:return None
        r=assess('reasoning',t,[{'task_sha256':digest(t),'status':status,'proof':p}],left())
        return r if r['status']=='PASS' and not r.get('rejected_certificates') and not r.get('incomplete_checks') else None
    if memory and left()>0:
        cached=memory.replay('reasoning',nt,min(left()/4,3))
        if cached['status']=='PASS':
            r=transfer(cached);trace.append({'method':'transfer','state':'VERIFIED' if r else 'REJECTED_OR_INCOMPLETE'})
            if r:return finish(r,'NORMALIZED_MEMORY')
        else:trace.append({'method':'transfer','state':'NO_VERIFIED_SOURCE'})
    # Each strategy is separately bounded. Failure changes the next attempted method.
    with tempfile.TemporaryDirectory() as d:
        path=Path(d)/'task.json';path.write_bytes(canonical(nt))
        for i,m in enumerate(order):
            if left()<.12 or budget<=0:break
            slice_seconds=min(left()*.65,max(.15,left()/(len(order)-i)))
            steps=max(1,budget//(len(order)-i));budget-=steps
            try:
                proc=subprocess.run([sys.executable,str(ROOT/'adaptive_strategy.py'),m,str(path),'--seconds',str(slice_seconds),'--steps',str(steps)],capture_output=True,timeout=slice_seconds)
                out=strict_json(proc.stdout) if proc.returncode==0 and len(proc.stdout)<=4_000_000 else {}
                p=out.get('proof')
            except (subprocess.TimeoutExpired,OSError,ValueError,TypeError,AttributeError):
                policy.record(context,m,False);trace.append({'method':m,'state':'TIMEOUT_OR_ERROR'});continue
            if not isinstance(p,dict):policy.record(context,m,False);trace.append({'method':m,'state':'NO_CANDIDATE'});continue
            c={'task_sha256':digest(nt),'status':'CERTIFIED_COUNTEREXAMPLE' if p.get('op')=='witness' else 'CERTIFIED_NONNEGATIVE','proof':p}
            nr=assess('reasoning',nt,[c],min(left()/2,5))
            r=transfer(nr) if nr['status']=='PASS' else None
            policy.record(context,m,r is not None)
            trace.append({'method':m,'state':'VERIFIED' if r else 'REJECTED_OR_INCOMPLETE'})
            if r:
                if memory and left()>.1:
                    saved=memory.remember('reasoning',nt,nr,min(left()/2,3));trace.append({'method':'normalized_memory','state':'STORED' if saved['status']=='PASS' else 'NOT_STORED'})
                return finish(r,'FRESH_PORTFOLIO')
    return finish(unknown('reasoning',t,'ADAPTIVE_EXHAUSTED'),'NONE')
