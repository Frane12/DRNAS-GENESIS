"""GENESIS 0.2: bounded trace-derived strategy synthesis and frozen policy selection.
Plans contain only primitive identifiers, not answers, parameters, or source names.
The legacy exact relation engine and checker are unchanged. No CDCL.
"""
import itertools, json, time, os, tempfile
from pathlib import Path
from genesis import Engine, Relation, key, verify
VERSION='0.2.0'
OPS=('C','D','A')
MAX_PLAN=6

def trace_program(t):
    if t[0]=='source': return ()
    if t[0]=='D': return trace_program(t[2])+('D',)
    if t[0]=='cancel': return trace_program(t[2])+trace_program(t[3])+('C',)
    raise ValueError('trace')

def synthesize(traces):
    """Enumerate abstractions, mutations, and compositions of audited traces."""
    plans=set()
    for t in traces:
        seq=trace_program(t)
        if not seq: continue
        # Alignment is a generic primitive, not a domain-specific formula.
        for n in range(1,min(len(seq),MAX_PLAN)+1):
            for i in range(len(seq)-n+1): plans.add(seq[i:i+n])
        # Compress D...C into A, for all possible nonoverlapping compressions.
        def compress(p):
            if len(p)<=MAX_PLAN: plans.add(p)
            for i in range(len(p)-1):
                if p[i:i+2]==('D','C'): compress(p[:i]+('A',)+p[i+2:])
                if p[i:i+2]==('D','A'): compress(p[:i]+('A',)+p[i+2:])
        compress(seq)
    seeds=sorted(plans,key=lambda p:(len(p),p))[:24]
    for a in seeds:
        for b in seeds:
            if len(a+b)<=MAX_PLAN: plans.add(a+b)
        for i in range(len(a)):
            for op in OPS: plans.add(a[:i]+(op,)+a[i+1:])
    return sorted((p for p in plans if p and p[-1] in ('C','A')),key=lambda p:(len(p),p))[:96]

def context(e):
    # No family label or target expression. Only visible input structure.
    return f'{e.mod}:{len(e.axes)}:{min(3,len(e.sources))}'

def rank(e,r):
    return (len({k[0] for k in r.row if k[0] not in e.target}),sum(k[0] not in e.target for k in r.row),len(r.row),sum(k[1]+k[2] for k in r.row))

def aligned(e,a,b):
    # Enumerate only shared auxiliary-field pairs. Every result has a replayable trace.
    for pa in sorted(a.row):
        if pa[0] in e.target: continue
        for pb in sorted(b.row):
            if pa[0]!=pb[0]: continue
            e.tick()
            ta,xa=max(pa[1],pb[1]),max(pa[2],pb[2]); aa,bb=a,b
            if ta+xa>e.max_order: continue
            for which,p in ((0,pa),(1,pb)):
                r=aa if which==0 else bb
                for axis,count in ((0,ta-p[1]),(1,xa-p[2])):
                    for _ in range(count):
                        r=e.lift(r,axis) if r and axis in e.axes else None
                if which==0: aa=r
                else: bb=r
            if aa and bb and aa.trace!=bb.trace:
                yield from e.cancel(aa,bb)

def execute(e,plan,beam=18):
    pool=[Relation(r,('source',i)) for i,r in enumerate(e.sources) if r]
    seen={key(r.row) for r in pool}
    for r in pool:
        e.tick()
        if e.goal(r) and verify(e.sources,r,e.mod): return r
    frontier=pool[:]
    for op in plan:
        fresh=[]
        if op=='D':
            candidates=(e.lift(r,axis) for r in frontier for axis in e.axes)
        else:
            pairs=((a,b) for a,b in itertools.combinations(pool,2) if id(a) in front_ids or id(b) in front_ids)
            front_ids={id(r) for r in frontier}
            candidates=(r for a,b in pairs for r in (e.cancel(a,b) if op=='C' else aligned(e,a,b)))
        for r in candidates:
            if not r or not r.row: continue
            k=key(r.row)
            if k in seen: continue
            seen.add(k)
            if e.goal(r) and verify(e.sources,r,e.mod): return r
            fresh.append(r)
        if not fresh:
            # A later primitive can still act on the existing pool.
            frontier=pool[:];continue
        frontier=sorted(fresh,key=lambda r:rank(e,r))[:beam]
        # Sources always retained; bounded intermediate beam.
        sources=[r for r in pool if r.trace[0]=='source']
        intermediate=[r for r in pool if r.trace[0]!='source']+frontier
        pool=sources+sorted(intermediate,key=lambda r:rank(e,r))[:beam]
        frontier=[r for r in frontier if any(r is q for q in pool)] or pool[:]
    return None

def attempt(e,plan,allowance):
    old=e.budget;e.budget=min(old,e.work+allowance)
    try:return execute(e,plan)
    except TimeoutError:return None
    finally:e.budget=old

def choose(memory,e):
    rows=memory['contexts'].get(context(e),memory['global'])
    return [tuple(row['plan']) for row in rows[:3]]

def discover(e,memory):
    tried=[]
    for plan in choose(memory,e):
        before=e.work;r=attempt(e,plan,max(1,e.budget//8));tried.append({'plan':plan,'work':e.work-before,'verified':bool(r)})
        if r:return r,'learned_plan',tried
        if time.monotonic()>=e.deadline:break
    r,mode=e.discover();return r,mode,tried

def train(traces,calibration):
    plans=synthesize(traces); stats={}; allrows={}
    for plan in plans:
        for rows,target,axes,mod in calibration:
            e=Engine(rows,target,axes=axes,mod=mod,max_order=3,budget=220,seconds=3)
            r=attempt(e,plan,220)
            for d in (allrows,stats.setdefault(context(e),{})):
                st=d.setdefault(plan,[0,0,0]);st[0]+=bool(r);st[1]+=e.work if r else 220;st[2]+=1
    def sorted_rows(d):
        return [dict(plan=list(p),verified=v[0],penalized_work=v[1],attempts=v[2]) for p,v in sorted(d.items(),key=lambda item:(-item[1][0],item[1][1],len(item[0]),item[0]))[:8]]
    return {'version':VERSION,'candidate_count':len(plans),'global':sorted_rows(allrows),'contexts':{c:sorted_rows(d) for c,d in stats.items()}}

def load(path):
    p=Path(path)
    if p.stat().st_size>65536:raise ValueError('memory size')
    d=json.loads(p.read_text())
    if d['version']!=VERSION:raise ValueError('version')
    for rows in [d['global'],*d['contexts'].values()]:
        if len(rows)>8:raise ValueError('count')
        for r in rows:
            if not 1<=len(r['plan'])<=MAX_PLAN or any(x not in OPS for x in r['plan']):raise ValueError('plan')
    return d

def save(path,d):
    p=Path(path)
    with tempfile.NamedTemporaryFile('w',dir=p.parent,delete=False) as f:
        json.dump(d,f,indent=2);f.write('\n');name=f.name
    os.replace(name,p)
