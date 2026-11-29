"""GENESIS 0.3: shared, proof-carrying adaptive agenda for linear relations.
Search operators remain programmed. Learning changes ordering, never validity.
"""
import heapq, time, itertools
from collections import Counter
from genesis import Relation, key, verify
from planner import choose
VERSION='0.3.0'

def discover(e, memory, adaptive=True):
    pool=[]; seen=set(); agenda={op:[] for op in ('C','A','D')}; serial=itertools.count()
    trials=Counter(); useful=Counter(); logs=[]; best=10**6; generated=0
    prior=Counter()
    for plan in choose(memory,e):
        prior.update(plan)
    if not adaptive: prior.clear()
    def aux(r):return {p[0] for p in r.row if p[0] not in e.target}
    def add_action(op,score,action):
        nonlocal generated
        # Queue maintenance is also metered. No unbounded free enumeration.
        e.tick(); generated+=1
        heapq.heappush(agenda[op],(score,next(serial),action))
    def accept(r):return e.goal(r) and verify(e.sources,r,e.mod)
    def insert(r):
        nonlocal best
        if not r or not r.row:return False
        k=key(r.row)
        if k in seen:return False
        seen.add(k); i=len(pool); pool.append(r)
        fields=aux(r);best=min(best,len(fields))
        if len(pool)>160:return True
        for j,b in enumerate(pool[:-1]):
            if not (fields & aux(b)):continue
            for pa in sorted(r.row):
                if pa[0] not in fields:continue
                for pb in sorted(b.row):
                    if pa[0]!=pb[0]:continue
                    dt,dx=max(pa[1],pb[1]),max(pa[2],pb[2])
                    shifts=(dt-pa[1],dx-pa[2],dt-pb[1],dx-pb[2])
                    if dt+dx>e.max_order or (0 not in e.axes and (shifts[0] or shifts[2])) or (1 not in e.axes and (shifts[1] or shifts[3])):continue
                    op='A' if any(shifts) else 'C'
                    # Estimate eliminated auxiliary fields; prefer smaller support,
                    # shared field removal, and cheap derivative alignment.
                    remaining=(fields|aux(b))-{pa[0]}
                    add_action(op,(len(remaining),sum(shifts),len(r.row)+len(b.row)),(i,j,pa,pb,shifts))
        for axis in e.axes:
            if max(t+x for _,t,x in r.row)<e.max_order:
                add_action('D',(len(fields),1,len(r.row)),(i,axis))
        return True
    try:
        for i,row in enumerate(e.sources):
            r=Relation(row,('source',i))
            if accept(r):return r,'source',dict(trials=trials,useful=useful,generated=generated,pool=len(pool),switches=0)
            insert(r)
        previous=None;switches=0
        while any(agenda.values()):
            e.tick()
            available=[op for op,h in agenda.items() if h]
            def score(op):
                q=agenda[op][0][0]
                # A small bounded utility bonus cannot overpower structural distance.
                utility=(useful[op]+1)/(trials[op]+2) if adaptive else 0
                return (q[0],q[1]+(2 if op=='D' else 0)-0.6*utility-0.05*min(3,prior[op]),q[2],op)
            op=min(available,key=score)
            if previous is not None and op!=previous:switches+=1
            previous=op;_,_,action=heapq.heappop(agenda[op]);trials[op]+=1
            if op=='D':
                i,axis=action;results=[e.lift(pool[i],axis)]
            else:
                i,j,pa,pb,shifts=action;a,b=pool[i],pool[j]
                for side in (0,1):
                    r=a if side==0 else b
                    for axis,count in enumerate(shifts[2*side:2*side+2]):
                        for _ in range(count):r=e.lift(r,axis) if r else None
                    if side==0:a=r
                    else:b=r
                if not a or not b:continue
                # Exact elimination is done by the original kernel.
                results=e.cancel(a,b)
            new=[]
            for r in results:
                if not r:continue
                if accept(r):
                    useful[op]+=1
                    return r,'adaptive_agenda',dict(trials=dict(trials),useful=dict(useful),generated=generated,pool=len(pool),switches=switches,progress=logs)
                if key(r.row) not in seen:new.append(r)
            productive=False
            for r in new:
                before=best
                if insert(r):
                    productive=True
                    if best<before:logs.append({'work':e.work,'auxiliary_fields':best,'operation':op})
            useful[op]+=int(productive)
            if len(pool)>160:break
    except TimeoutError:pass
    return None,'UNKNOWN',dict(trials=dict(trials),useful=dict(useful),generated=generated,pool=len(pool),switches=locals().get('switches',0),progress=logs)
