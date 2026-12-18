#!/usr/bin/env python3
"""DRNAS-SAT16: source-audited BDD path volume under partial CNF assignment.

Experimental diagnostic. Counts accepting assignments within each BDD, not
jointly compatible SAT models. It never reports UNSAT or SAT without full model
validation. No changes to DRNAS-SAT GitHub main.
"""
import argparse, collections, hashlib, itertools, json, math, statistics, time
from pathlib import Path
from DRNAS_SAT1_Horn_Prototype import read_dimacs,extract_groups,horn_complete
from DRNAS_SAT1_BDD_Horn_Experiment import extract_bdds
from DRNAS_SAT13_Fast_UP import UnitPropagation

class LocalPathCounter:
    def __init__(self,n,clauses,groups):
        self.n,self.clauses,self.groups=n,clauses,groups
        self.selvars={x for g in groups for x in g}
        self.gid={x:j for j,g in enumerate(groups) for x in g}
        self.node,self.machines,self.owner=extract_bdds(n,clauses,groups,self.selvars)
        cs={tuple(sorted(c)) for c in clauses}
        self.orders=[];self.levels=[];self.level_of=[]
        for m in self.machines:
            assert (m.root,) in cs and (m.yes,) in cs and (-m.no,) in cs
            order=sorted(m.selectors,key=lambda x:self.gid[x]);loc={x:i for i,x in enumerate(order)}
            lev={p:loc[self.node[p][0]] for p in m.nodes}
            lev[m.yes]=lev[m.no]=len(order)
            for p in m.nodes:
                x,lo,hi=self.node[p]
                assert tuple(sorted((-p,x,lo))) in cs
                assert tuple(sorted((-p,-x,hi))) in cs
                assert lev[lo]>lev[p] and lev[hi]>lev[p], 'non-monotone BDD'
            self.orders.append(order);self.levels.append(lev);self.level_of.append(loc)

    def local_count(self,mi,state):
        """Exact accepted assignments to machine-local selector bits, under fixed literals.
        Counts skipped BDD levels as free or forced selector bits. Does not account
        for inter-machine one-hot or Horn constraints.
        """
        m=self.machines[mi];order=self.orders[mi];level=self.levels[mi]
        free=[0]
        for x in order:free.append(free[-1]+int(state.get(x,0)==0))
        dp={m.yes:1,m.no:0}
        for p in m.nodes: # bottom up
            x,lo,hi=self.node[p]
            i=level[p]
            v=state.get(x,0)
            a=(dp[lo] << (free[level[lo]]-free[i+1])) if v!=1 else 0
            b=(dp[hi] << (free[level[hi]]-free[i+1])) if v!=-1 else 0
            dp[p]=a+b
        return dp[m.root] << free[level[m.root]]

    def counts(self,state):return [self.local_count(mi,state) for mi in range(len(self.machines))]

    def audit_bruteforce(self,mi,state=None,max_vars=16):
        state=state or {}
        m=self.machines[mi];order=self.orders[mi]
        if len(order)>max_vars:return None
        def eval_path(assign):
            q=m.root
            while q in self.node:
                x,lo,hi=self.node[q];q=hi if assign[x] else lo
            return q==m.yes
        brute=sum(eval_path(dict(zip(order,bits))) for bits in itertools.product((0,1),repeat=len(order))
                  if all((not state.get(x,0)) or (state[x]==(1 if b else -1)) for x,b in zip(order,bits)))
        actual=self.local_count(mi,state)
        assert brute==actual, f'BDD count mismatch {mi} {brute} {actual}'
        return actual


def run(cnf,prefix_file=None,limit=159,lookahead=0):
    t=time.perf_counter();raw=Path(cnf).read_bytes();n,clauses=read_dimacs(cnf)
    groups,selvars=extract_groups(clauses); assert all(sum(l>0 and l not in selvars for l in c)<=1 for c in clauses)
    b=LocalPathCounter(n,clauses,groups)
    up=UnitPropagation(n,clauses)
    bad,root,_=up.propagate();assert not bad,'input inconsistent under root UP'
    root_counts=b.counts(root)
    assert all(root_counts),'root BDD path count zero'
    result={'instance':Path(cnf).name,'sha256':hashlib.sha256(raw).hexdigest(),
            'variables':n,'clauses':len(clauses),'groups':len(groups),'machines':len(b.machines),
            'bdd_states':len(b.node),'bdd_selector_bits_by_machine':[len(o) for o in b.orders],
            'root_accepting_local_assignments':[str(z) for z in root_counts],
            'root_path_volume_log2':round(sum(math.log2(x) for x in root_counts),4),
            'root_up_assigned':len(root),
            'local_not_global':'Individual BDD accepted assignments, NOT jointly compatible SAT models.'}
    if not prefix_file:
        result['elapsed_s']=round(time.perf_counter()-t,3);return result
    prefixes=[]
    for line in Path(prefix_file).read_text().splitlines():
        a=[int(k) for k in line.split()];
        if a: prefixes.append(a)
    if limit:prefixes=prefixes[:limit]
    records=[];total_probes=0
    for idx,prefix in enumerate(prefixes):
        bad,state,scans=up.propagate(prefix)
        assert not bad,'Unexpected invalid filtered prefix'
        cnt=b.counts(state)
        scalar=sum(math.log2(v) for v in cnt) if all(cnt) else float('-inf')
        doms=[]
        for j,g in enumerate(groups):
            if any(state.get(x)==1 for x in g):continue
            opts=[x for x in g if state.get(x,0)!=-1]
            doms.append((len(opts),j,opts))
        doms.sort()
        r={'id':idx,'prefix':prefix,'up_assigned':len(state),
           'local_path_volume_log2':round(scalar,4) if math.isfinite(scalar) else None,
           'zero_local_machines':sum(x==0 for x in cnt),
           'min_local_log2':round(min(math.log2(v) if v else -1 for v in cnt),3),
           'unassigned_groups':len(doms),'minimum_group_domain':doms[0][0] if doms else 0}
        if lookahead and doms:
            step=[]
            for _,j,opts in doms[:lookahead]:
                cands=[]
                for x in opts:
                    dead,st,_=up.propagate(prefix+[x]);total_probes+=1
                    if dead:cands.append({'x':x,'status':'UP_CONFLICT'});continue
                    ct=b.counts(st)
                    loc_score=sum(math.log2(y) for y in ct) if all(ct) else None
                    cands.append({'x':x,'status':'POSSIBLE' if loc_score is not None else 'ZERO_LOCAL_PATH',
                                  'log2_local_paths':round(loc_score,3) if loc_score is not None else None,
                                  'up_assigned':len(st)})
                step.append({'group':j,'candidates':cands})
            r['lookahead']=step
        records.append(r)
    volumes=[x['local_path_volume_log2'] for x in records if x['local_path_volume_log2'] is not None]
    result['prefix_audit']={'count':len(records), 'zero_local_machine_cases':sum(r['zero_local_machines']>0 for r in records),
                            'min_log2':min(volumes) if volumes else None,'median_log2':statistics.median(volumes) if volumes else None,
                            'max_log2':max(volumes) if volumes else None,
                            'range_log2_bits':round(max(volumes)-min(volumes),4) if volumes else None,
                            'lookahead_up_probes':total_probes,
                            'record_count':len(records)}
    result['records']=records
    result['elapsed_s']=round(time.perf_counter()-t,3)
    return result

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('cnf');parser.add_argument('--prefixes');parser.add_argument('--limit',type=int,default=159);parser.add_argument('--lookahead',type=int,default=0);parser.add_argument('--output')
    a=parser.parse_args()
    report=run(a.cnf,a.prefixes,a.limit,a.lookahead)
    if a.output:Path(a.output).write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n')
    concise={k:v for k,v in report.items() if k!='records'}
    print(json.dumps(concise,indent=2,ensure_ascii=False))
