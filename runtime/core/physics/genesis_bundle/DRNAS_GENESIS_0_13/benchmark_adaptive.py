"""Fresh synthetic paired evaluation; no target expression is sent to search."""
import json, random, time, hashlib
from pathlib import Path
from genesis import Engine,field as F,key,verify,Relation
from planner import load,discover as old,attempt
from adaptive import discover
ROOT=Path(__file__).parent
SEED=27110317

def panel(seed,n):
    rng=random.Random(seed)
    for i in range(n):
        mod=2 if i%6==0 else 0
        axes=() if i%6 in (0,1) else (0,1)
        length=2+i%5; names=[f'f_{rng.getrandbits(48):012x}' for j in range(length+1)]
        rows=[]; expected={}; coefs=[1 if mod else rng.randint(1,7) for _ in range(length)]
        ts=xs=0
        # Compose a chain with each edge having a derivative on either side.
        # Only one net derivative axis per edge, so the telescoping reference is explicit.
        for j,a in enumerate(coefs):
            t,x=(0,0) if not axes else rng.choice([(1,0),(0,1),(0,0)])
            ts+=t;xs+=x
            row={F(names[j],t,x):1,F(names[j+1]):-a}
            if mod and j==length-1:row[F('1')]=1
            if not mod:
                m=rng.choice([-3,-2,-1,1,2,3]);row={k:v*m for k,v in row.items()}
            rows.append(row)
        target=[names[0],names[-1]];prod=1
        for a in coefs:prod*=a
        expected={F(names[0],ts,xs):1,F(names[-1]):-prod}
        if mod:expected={F(names[0]):1,F(names[-1]):1,F('1'):1}
        # Distractor component sharing neither endpoint nor chain variable.
        if i%3==0:
            p,q=[f'd_{rng.getrandbits(48):012x}' for _ in range(2)];rows.append({F(p):1,F(q):1})
        rng.shuffle(rows)
        yield dict(id=i,family='parity' if mod else 'algebra' if not axes else 'derivative_chain',rows=rows,target=target,axes=axes,mod=mod,max_order=max(1,ts+xs),expected=expected)

def main():
    mem=load(ROOT/'policy.json'); records=[]
    for case in panel(SEED,48):
        rec={'id':case['id'],'family':case['family'],'arms':{},'input':{'rows':[[[*p,str(v)] for p,v in sorted(r.items())] for r in case['rows']],**{k:case[k] for k in ['target','axes','mod','max_order']},'expected':[[*p,str(v)] for p,v in sorted(case['expected'].items())]}}
        arms=['cold','fixed','v02','static_agenda','adaptive'];i=case['id']%len(arms)
        for arm in arms[i:]+arms[:i]:
            e=Engine(case['rows'],case['target'],axes=case['axes'],mod=case['mod'],max_order=case['max_order'],budget=3000,seconds=5); start=time.monotonic(); stats={}
            if arm=='cold':r,mode=e.discover()
            elif arm=='fixed':
                r=attempt(e,('A',)*6,375)
                if r:mode='fixed'
                else:r,mode=e.discover()
            elif arm=='v02':r,mode,stats=old(e,mem)
            else:r,mode,stats=discover(e,mem,adaptive=arm=='adaptive')
            valid=bool(r and verify(e.sources,r,e.mod));match=bool(valid and key(r.row)==key(Engine([case['expected']],case['target'],axes=case['axes'],mod=case['mod'],max_order=case['max_order']).sources[0]))
            rec['arms'][arm]={'verified':valid,'expected':match,'work':e.work,'seconds':time.monotonic()-start,'mode':mode,'stats':stats,'row':[[*p,str(v)] for p,v in sorted(r.row.items())] if r else None,'trace':r.trace if r else None}
        records.append(rec)
    def summary(rows):return {arm:{'verified':sum(r['arms'][arm]['verified'] for r in rows),'expected':sum(r['arms'][arm]['expected'] for r in rows),'work':sum(r['arms'][arm]['work'] for r in rows),'seconds':round(sum(r['arms'][arm]['seconds'] for r in rows),5)} for arm in ['cold','fixed','v02','static_agenda','adaptive']}
    e=Engine([{F('a'):1,F('b'):1},{F('c'):1,F('d'):1}],['a'],axes=(),budget=100);assert discover(e,mem)[0] is None
    e=Engine([{F('a'):1,F('b'):1},{F('b'):1,F('c'):1}],['a','c'],axes=(),budget=1);assert discover(e,mem)[0] is None
    e=Engine([{F('a'):1,F('b'):1},{F('b'):1,F('c'):1}],['a','c'],axes=(),budget=100);r,_,_=discover(e,mem);assert r
    forged=Relation(dict(r.row),r.trace);p=next(iter(forged.row));forged.row[p]+=1;assert not verify(e.sources,forged)
    report={'version':'0.3.0','seed':SEED,'hashes':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in ['adaptive.py','genesis.py','planner.py','policy.json','benchmark_adaptive.py']},'summary':summary(records),'families':{f:summary([r for r in records if r['family']==f]) for f in sorted({r['family'] for r in records})},'controls':{'disconnected':'UNKNOWN','budget':'UNKNOWN','forged':'REJECTED'},'cases':records}
    (ROOT/'results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps({k:v for k,v in report.items() if k!='cases'},indent=2))
if __name__=='__main__':main()
