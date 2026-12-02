#!/usr/bin/env python3
"""Measured autonomous frontier: reviewed heat/Picard operators, scoped evidence.

The planner learns empirical rule yield. SAT gates the chosen typed experiment;
analytic assumptions remain external. Performance metadata is never a premise.
"""
import argparse
import collections
import copy
import json
import math
import sys
import time
from fractions import Fraction as Q
from pathlib import Path
import ns_sat_autonomous23 as prior
import ns_sat_nonlinear_reference23 as nonlinear

g, lg, require = prior.g, prior.lg, prior.require
temporal, old = prior.time22, prior.old
SCHEMA = 'DRNAS_NS_AUTONOMOUS_MEMORY24_V1'
SCOPE = 'R3_MEASURED_AUTONOMOUS_FRONTIER_CONDITIONAL'
MATERIAL = Q(1, 1000)  # 0.1% relative improvement, scheduling only.
METHODS = {'picard1': 1, 'picard2': 2}


def stage_evaluation(atoms, pairs, mask, start, end, eps, b, a, method):
    if method in METHODS:
        require(start == 0, 'nonlinear reference must start at original time zero')
        n = nonlinear.stage(atoms, pairs, mask, start, end, eps, b, a, METHODS[method])
        valid = nonlinear.audit_stage(atoms, pairs, n, mask, start, end, eps, b, a, METHODS[method])
        row = dict(n['heat'])
        row.update({k: n[k] for k in ('J', 'F', 'V', 'H', 'B', 'Xstar', 'Y', 'c', 'admitted')})
        row['nonlinear_ledger'] = n
        return row, valid, Q(n['correction'])
    fn, audit = ((prior.tight_stage, prior.audit_tight) if method == 'tight'
                 else (temporal.stage, temporal.audit_stage))
    row = fn(atoms, pairs, mask, start, end, eps, b, a)
    return row, audit(atoms, pairs, row, mask, start, end, eps, b, a), Q(0)


def gain_against(row, earlier):
    """Best-so-far gain; failed-stage ratios are diagnostics, not PDE claims."""
    accepted = [r for r in earlier if r['status'] == 'ADMITTED_CONDITIONAL']
    result = dict(new_case=False, clock_relative='0', gap_relative='0',
                  stages_gained=0, material=False, reward='0')
    if row['admitted']:
        if not accepted:
            result.update(new_case=True, material=True, reward='10')
        else:
            best = min(Q(r['clock']) for r in accepted)
            delta = max(Q(0), (best-Q(row['clock']))/best) if best else Q(0)
            result['clock_relative'] = str(delta)
            if delta >= MATERIAL:
                result.update(material=True, reward=str(delta))
    elif not accepted:
        failed = [r for r in earlier if r['status'] == 'UNKNOWN_CATALOG']
        completed = max((r['completed_stages'] for r in failed), default=0)
        gained = max(0, row['completed_stages']-completed)
        comparable = [Q(r['failure_ratio']) for r in failed
                      if r['failure_stage'] == row['failure_stage'] and r['failure_ratio'] is not None]
        if comparable and row['failure_ratio'] is not None:
            gap = max(Q(0), min(comparable)-1)
            now = max(Q(0), Q(row['failure_ratio'])-1)
            delta = max(Q(0), (gap-now)/gap) if gap else Q(0)
            result['gap_relative'] = str(delta)
        result['stages_gained'] = gained
        delta = Q(result['gap_relative'])
        if gained or delta >= MATERIAL:
            result.update(material=True, reward=str(Q(gained)+delta))
    return result


class Engine(prior.Engine):
    def __init__(self, policy='adaptive'):
        super().__init__()
        require(policy in ('adaptive', 'fixed'), 'unknown scheduling policy')
        self.policy = policy
        self.operator_sha = prior.fingerprint([self.operator_sha, lg.sha(Path(__file__)),
                                               lg.sha(Path(nonlinear.__file__))])
        self.baseline = {}
        self.migration = None

    def validate(self, task):
        surrogate = copy.deepcopy(task)
        for i, stage in enumerate(surrogate['stages']):
            if stage['method'] in METHODS:
                require(i == 0 and stage['mask'] != 0, 'unsupported nonlinear stage')
                stage['method'] = 'coarse'
        super().validate(surrogate)
        return prior.fingerprint(task)

    def evaluate(self, task):
        key = self.validate(task)
        atoms, tau, raw, pairs = self.sources[task['case']]
        start = Q(0); previous = None; removed = Q(0)
        records = []; I = V = Q(0); reason = None
        for i, s in enumerate(task['stages']):
            mask = s['mask']; b, a = Q(s['b']), Q(s['a'])
            end = None if s['end'] is None else Q(s['end'])
            heat_drop = Q(0) if previous is None else temporal.dropped(atoms, previous['mask'], mask, start)
            if previous is None:
                eps = temporal.initial_error(atoms, tau, mask)
                require(eps == tau+sum((x['m'] for j,x in enumerate(atoms) if not (mask>>j)&1), Q(0)),
                        'initial error lost')
            else:
                direct = sum((x['m']*temporal.exp_decay(x['L']**2*start)
                              for j,x in enumerate(atoms) if (previous['mask']^mask)&(1<<j)), Q(0))
                require(heat_drop == direct, 'dropped heat drift')
                eps = Q(previous['Xstar'])+heat_drop+removed
            row, valid, correction = stage_evaluation(atoms,pairs,mask,start,end,eps,b,a,s['method'])
            records.append(dict(method=s['method'], dropped_heat_cap=str(heat_drop),
                                removed_correction_cap=str(removed), dropped_cap=str(heat_drop+removed),stage=row))
            if not valid:
                if eps >= b: reason = 'ENTRY_CAP' if i == 0 else 'HANDOFF_CAP'
                elif row['Xstar'] is None: reason = 'COMPUTATION_BUDGET'
                elif eps+Q(row['F']) >= b: reason = 'NONLINEAR_DEFECT'
                else: reason = 'GROWTH_BUDGET'
                break
            I += Q(row['Y']); V += Q(row['V'])
            previous = row; removed = correction; start = end
        admitted = reason is None
        require(not admitted or len(records)==len(task['stages']), 'partial schedule promoted')
        failed = records[-1]['stage'] if not admitted else None
        ratio = None if admitted or failed['Xstar'] is None else str(Q(failed['Xstar'])/Q(failed['b']))
        return dict(task_id=key,case=task['case'],scope=SCOPE,descriptor_scope=self.targets[task['case']]['scope'],
                    records=records,admitted=admitted,status='ADMITTED_CONDITIONAL' if admitted else 'UNKNOWN_CATALOG',
                    reason='CERTIFIED_SCHEDULE' if admitted else reason,
                    failure_stage=None if admitted else len(records)-1,
                    completed_stages=len(records) if admitted else len(records)-1,failure_ratio=ratio,
                    error_clock=str(I) if admitted else None, reference_clock=str(V) if admitted else None,
                    clock=str(I+V) if admitted else None, registered_nhc_certificate=False,universal_regularity='UNKNOWN')

    def bootstrap(self):
        super().bootstrap()
        self.set_baseline()

    def set_baseline(self):
        require(len(self.seeds)==len(self.targets) and {z['task']['case'] for z in self.seeds}==set(self.targets),
                'seed coverage drift')
        for seed in self.seeds:
            row = self.evaluate(seed['task'])
            require(row['status']==seed['prediction'], 'seed prediction drift')
            self.baseline[row['case']] = self.compact(row)

    def earlier(self, name):
        return [self.baseline[name]]+[h['result'] for h in self.history if h['task']['case']==name]

    def derive(self, task, row):
        generated = super().derive(task,row)
        # Picard correction only on the first, original-time interval. When a
        # nonlinear interval is split its successor returns to the heat reference.
        first = task['stages'][0]
        if first['mask'] and first['method'] in ('coarse','tight','picard1'):
            levels = (1,2) if first['method'] in ('coarse','tight') else (2,)
            for level in levels:
                child = copy.deepcopy(task); child['stages'][0]['method'] = 'picard'+str(level)
                generated.append(('PICARD_ORDER_'+str(level),child))
        if first['method'] in METHODS:
            for method in ('coarse','tight'):
                child=copy.deepcopy(task);child['stages'][0]['method']=method
                generated.append(('RETURN_TO_'+method.upper(),child))
            if len(task['stages']) < prior.MAX_STAGES:
                atoms=self.sources[task['case']][0]
                top=max(x['L'] for i,x in enumerate(atoms) if first['mask']&(1<<i))
                cut=Q(first['end'])/2 if first['end'] is not None else Q(1)/top**2
                child=copy.deepcopy(task);left=copy.deepcopy(first);right=copy.deepcopy(first)
                left['end']=str(cut);right['method']='coarse'
                child['stages'][:1]=[left,right]
                generated.append(('NONLINEAR_TO_HEAT_HANDOFF',child))
        unique={}
        for rule, child in generated:
            try: key=self.validate(child)
            except (ValueError,TypeError,KeyError,ArithmeticError): continue
            if key != row['task_id']: unique.setdefault(key,(rule,child))
        return list(unique.values())

    def pool(self):
        # Same candidate language and complete seed coverage in both benchmark arms.
        seeds=[];feedback={}
        for seed in self.seeds:
            task=seed['task'];key=self.validate(task)
            if key not in self.used:
                seeds.append(dict(task_id=key,task=task,parent=None,depth=0,rule='SEED_ORCH22',prediction=seed['prediction']))
        for h in self.history:
            if h['depth']>=prior.MAX_DEPTH:continue
            for rule,task in self.derive(h['task'],self.rows[h['task_id']]):
                key=self.validate(task)
                if key not in self.used:
                    feedback.setdefault(key,dict(task_id=key,task=task,parent=h['task_id'],depth=h['depth']+1,
                                                 rule=rule,prediction='UNTESTED'))
        if seeds:
            ranked=sorted(seeds,key=lambda z:z['task']['case'])
        elif self.policy=='fixed':
            ranked=sorted(feedback.values(),key=lambda z:(z['depth'],z['task_id']))
        else:
            counts=collections.Counter(h['task']['case'] for h in self.history)
            solved={name for name in self.targets if any(r['status']=='ADMITTED_CONDITIONAL' for r in self.earlier(name))}
            stats={}
            for h in self.history:
                if h.get('elapsed_seconds') is None or h['parent'] is None:continue
                context=self.rows[h['parent']]['reason'];key=(h['rule'],context)
                reward,cost,n=stats.get(key,(Q(0),Q(0),0))
                stats[key]=(reward+Q(h['gain']['reward']),cost+Q(str(h['elapsed_seconds'])),n+1)
            explore=len(self.history)%5==0
            def score(z):
                context=self.rows[z['parent']]['reason']
                reward,cost,n=stats.get((z['rule'],context),(Q(0),Q(0),0))
                # Explicit exploration plus measured utility per second. Fixed
                # order has no privileged family; tiny gains yield zero reward.
                utility=reward/max(cost,Q(1,1000))+Q(1,n+1)
                name=z['task']['case']
                if explore:return (counts[name],n,z['depth'],z['task_id'])
                return (name in solved,-utility,counts[name],z['depth'],z['task_id'])
            ranked=sorted(feedback.values(),key=score)
        return ranked[:16],seeds,list(feedback.values())

    def save(self,path):
        g.dump(path,dict(schema=SCHEMA,goal=prior.GOAL,operator_sha256=self.operator_sha,
                        target_hashes=self.target_hashes,seeds=self.seeds,history=self.history,
                        policy=self.policy,migration=self.migration,
                        memory_role='SCHEDULING_ONLY_NO_THEOREM_IMPORT',universal_regularity='UNKNOWN'))

    def restore(self,path):
        mem=lg.read(path)
        require(mem['schema']==SCHEMA and mem['goal']==prior.GOAL and mem['operator_sha256']==self.operator_sha
                and mem['target_hashes']==self.target_hashes and mem['policy']==self.policy,
                'memory revision, policy or descriptor mismatch; explicit migration required')
        self.seeds=mem['seeds'];self.set_baseline();self.migration=mem.get('migration')
        self.restore_history(mem['history'], legacy=False)

    def restore_history(self, entries, legacy):
        require(len(entries)<=prior.MAX_HISTORY,'memory budget exceeded')
        seed_ids={self.validate(z['task']) for z in self.seeds}
        for original in entries:
            entry=copy.deepcopy(original);task=entry['task'];key=self.validate(task)
            require(key==entry['task_id'] and key not in self.used,'duplicate history')
            if entry['parent'] is None:
                require(key in seed_ids and entry['depth']==0 and entry['rule']=='SEED_ORCH22','foreign seed')
            else:
                parent=next((h for h in self.history if h['task_id']==entry['parent']),None)
                require(parent is not None and entry['depth']==parent['depth']+1<=prior.MAX_DEPTH,'foreign parent')
                require((entry['rule'],task) in self.derive(parent['task'],self.rows[parent['task_id']]),'illegal derivation')
            row=self.evaluate(task)
            require(self.compact(row)==entry['result'] and entry['native_admission']==('SAT' if row['admitted'] else 'UNSAT'),
                    'saved arithmetic drift')
            gain=gain_against(row,self.earlier(task['case']))
            if legacy:
                entry.update(gain=gain,elapsed_seconds=None,graph=None,legacy_scheduling_only=True)
            else:
                require(entry['gain']==gain,'saved utility drift')
                elapsed=entry['elapsed_seconds']
                require(elapsed is None or (type(elapsed) in (float,int) and math.isfinite(elapsed) and 0<=elapsed<=86400),
                        'invalid scheduling cost')
            self.history.append(entry);self.used.add(key);self.rows[key]=row

    def migrate23(self,path):
        legacy=prior.Engine();legacy.restore(path)
        self.seeds=legacy.seeds;self.set_baseline()
        self.restore_history(legacy.history,legacy=True)
        self.migration=dict(from_schema=prior.SCHEMA,source_sha256=lg.sha(path),
                            revalidated_entries=len(legacy.history),proof_receipts_imported=0)


def proof(out,task,row,source,seconds):
    out.mkdir();I,V,L=map(Q,(row['error_clock'],row['reference_clock'],row['clock']));R=nonlinear.R
    premises=[R(I=1),R(V=1),R(P=1),R(N=1),R(DH=1),R(I=-1,constant=I),R(V=-1,constant=V),
              R(I=1,V=1,P=-1),R(I=1,N=-1),R(P=2,DH=-1)]
    nodes=[('gradient_clock',premises,R(P=-1,constant=L),'ENTAILED_SCOPED'),
           ('curl_error_clock',premises,R(N=-1,constant=I),'ENTAILED_SCOPED'),
           ('missing_error_clock',premises[:5]+premises[6:],R(N=-1,constant=I),'UNKNOWN_NOT_ENTAILED')]
    for i in range(1,len(row['records'])):
        previous=row['records'][i-1]['stage'];now=row['records'][i]
        x=Q(previous['Xstar']);d=Q(now['dropped_heat_cap']);h=Q(now['removed_correction_cap']);e=Q(now['stage']['epsilon'])
        require(x+d+h==e,'handoff error reset')
        base=[R(s=1),R(e=1),R(h=1),R(z=1),R(s=-1,constant=x),R(e=-1,constant=d),
              R(h=-1,constant=h),R(s=1,e=1,h=1,z=-1)]
        nodes.extend([(f'handoff_{i}',base,R(z=-1,constant=e),'ENTAILED_SCOPED'),
                      (f'missing_correction_{i}',base[:6]+base[7:],R(z=-1,constant=e),'UNKNOWN_NOT_ENTAILED')])
    receipts=[]
    for name,premises,claim,want in nodes:
        msg=dict(schema='DRNAS_NS_AUTONOMOUS24_PROOF',scope=SCOPE,case=task['case'],source=source,node=name,
                 descriptor_sha256=task['descriptor_sha256'],
                 analytic_premises='ORCH22 perturbation; ORCH23 finite Picard residual; full correction and error handoff; continuation',
                 rows=old.pc.canonical_rows(premises),claim=old.pc.canonical_rows([claim])[0])
        value=lg.emit(out,name,msg,premises,claim,want,seconds)
        require((value is not None)==(want=='ENTAILED_SCOPED'),'proof export drift')
        try:lg.replay(out,name,dict(msg,scope='T3'),premises,claim,want)
        except ValueError:pass
        else:raise ValueError('foreign scope accepted')
        receipts.append(dict(node=name,verdict=want,sha256=lg.sha(out/name/'receipt.json')))
    return dict(entailed=sum(r['verdict']=='ENTAILED_SCOPED' for r in receipts),
                unknown=sum(r['verdict']=='UNKNOWN_NOT_ENTAILED' for r in receipts),receipts=receipts)


def iterate(engine,out,seconds):
    started=time.monotonic();pool,seeds,feedback=engine.pool()
    if not pool:return None
    out.mkdir();g.dump(out/'candidates.json',pool);pool=lg.read(out/'candidates.json')
    decisions=[];old.native(out,'contradictory_empty_pool',pool,set(),decisions)
    chosen=old.native(out,'choose_ranked_experiment',pool,{1},decisions)
    require(chosen==1,'ranked native selection drift')
    selected=pool[0];task=selected['task'];key=engine.validate(task)
    require(key==selected['task_id'] and key not in engine.used,'duplicate experiment')
    row=engine.evaluate(task);ev=out/'evaluation';ev.mkdir()
    atoms,tau,raw,pairs=engine.sources[task['case']]
    for name,value in [('target',engine.targets[task['case']]),('source_pairs',raw),('full_pairs',pairs),('task',task),('candidates',[row])]:
        g.dump(ev/(name+'.json'),value)
        require(lg.read(ev/(name+'.json'))==value,'archive drift')
    require(lg.read(ev/'candidates.json')[0]==engine.evaluate(lg.read(ev/'task.json')),'arithmetic replay drift')
    admission=[];old.native(ev,'strict_admission',[row],{1} if row['admitted'] else set(),admission)
    g.dump(out/'decisions.json',decisions);g.dump(ev/'decisions.json',admission)
    source={name+'_sha256':lg.sha(ev/(name+'.json')) for name in ('target','source_pairs','full_pairs','task','candidates','decisions')}
    source.update(source_revision=lg.git_head(prior.ROOT),consumer_sha256=lg.sha(Path(__file__)),
                  selection_sha256=lg.sha(out/'decisions.json'))
    graph=proof(ev/'graph',task,row,source,seconds) if row['admitted'] else None
    gain=gain_against(row,engine.earlier(task['case']))
    elapsed=time.monotonic()-started
    entry=dict(task_id=key,task=task,parent=selected['parent'],depth=selected['depth'],rule=selected['rule'],
               result=engine.compact(row),native_admission=admission[0]['status'],evidence=source,graph=graph,
               gain=gain,elapsed_seconds=round(elapsed,9))
    engine.history.append(entry);engine.rows[key]=row;engine.used.add(key)
    g.dump(out/'result.json',entry)
    print('NS_ORCH24_ITERATION',json.dumps(dict(iteration=len(engine.history),case=task['case'],rule=entry['rule'],
          method=task['stages'][0]['method'],status=row['status'],reason=row['reason'],gain=gain,
          elapsed_seconds=entry['elapsed_seconds'])),flush=True)
    return entry


def summary(engine,added,before,elapsed,stop):
    pool,seeds,feedback=engine.pool();obligations=engine.obligations(seeds,feedback)
    best={}
    for name in engine.targets:
        rows=engine.earlier(name);accepted=[r for r in rows if r['status']=='ADMITTED_CONDITIONAL']
        base=engine.baseline[name]
        clock=min((Q(r['clock']) for r in accepted),default=None)
        best[name]=dict(baseline_status=base['status'],status='ADMITTED_CONDITIONAL' if accepted else 'UNKNOWN_CATALOG',
                        baseline_clock=base['clock'],best_clock=None if clock is None else str(clock),
                        best_completed_stages=max((r['completed_stages'] for r in rows),default=0),
                        best_failure_ratio_by_stage={str(stage):str(min(Q(r['failure_ratio']) for r in rows
                            if r['failure_stage']==stage and r['failure_ratio'] is not None))
                            for stage in {r['failure_stage'] for r in rows if r['failure_ratio'] is not None}})
    new=sum(v['baseline_status']=='UNKNOWN_CATALOG' and v['status']=='ADMITTED_CONDITIONAL' for v in best.values())
    material_clocks=sum(v['baseline_clock'] is not None and Q(v['baseline_clock'])>0
                        and (Q(v['baseline_clock'])-Q(v['best_clock']))/Q(v['baseline_clock'])>=MATERIAL for v in best.values())
    return dict(schema='DRNAS_NS_AUTONOMY24_METRICS',policy=engine.policy,history_before=before,history_after=len(engine.history),
                iterations=len(added),feedback_generated=sum(e['parent'] is not None for e in added),
                distinct_tasks=len(engine.used),elapsed_seconds=elapsed,stop_reason=stop,
                new_admitted_cases=new,material_clock_cases=material_clocks,
                material_unknown_progress_events=sum(e['gain']['material'] and e['result']['status']=='UNKNOWN_CATALOG' for e in added),
                material_events=sum(e['gain']['material'] for e in added),
                material_events_per_minute=sum(e['gain']['material'] for e in added)*60/elapsed if elapsed else 0,
                native_admission_sat=sum(e['native_admission']=='SAT' for e in added),
                native_admission_unsat=sum(e['native_admission']=='UNSAT' for e in added),
                nonlinear_attempts=sum(e['task']['stages'][0]['method'] in METHODS for e in added),
                untested_seeds=len(seeds),generated_frontier=len(feedback),obligations=obligations,
                rule_yield={rule:dict(attempts=sum(e['rule']==rule for e in added),
                    material_events=sum(e['rule']==rule and e['gain']['material'] for e in added),
                    elapsed_seconds=sum(e['elapsed_seconds'] for e in added if e['rule']==rule),
                    reward=str(sum((Q(e['gain']['reward']) for e in added if e['rule']==rule),Q(0))))
                    for rule in sorted({e['rule'] for e in added})},
                material_relative_threshold=str(MATERIAL),best_by_case=best,
                registered_nhc_certificate=False,universal_regularity='UNKNOWN',memory_role='SCHEDULING_ONLY')


def run(out,steps=48,budget=90,policy='adaptive',prior_path=None,migrate=False):
    started=time.monotonic();out.mkdir(parents=True,exist_ok=False)
    engine=Engine(policy)
    if prior_path:
        if migrate:engine.migrate23(prior_path)
        else:engine.restore(prior_path)
    else:engine.bootstrap()
    setup=time.monotonic()-started;before=len(engine.history);added=[];stop='ITERATION_BUDGET'
    for _ in range(steps):
        if time.monotonic()-started>=budget:stop='WALL_BUDGET';break
        if len(engine.history)>=prior.MAX_HISTORY:stop='MEMORY_LIMIT_REVIEW';break
        entry=iterate(engine,out/('iteration_%05d'%(len(engine.history)+1)),10)
        if entry is None:stop='FRONTIER_EXHAUSTED';break
        added.append(entry);engine.save(out/'memory.json')
    engine.save(out/'memory.json')
    result=summary(engine,added,before,time.monotonic()-started,stop)
    result.update(setup_seconds=setup,wall_budget_seconds=budget,iteration_budget=steps,
                  budget_note='Admission of new iterations stops at deadline; an in-flight audited iteration finishes and actual cost is reported.',
                  migration=engine.migration,operator_sha256=engine.operator_sha)
    g.dump(out/'summary.json',result)
    print('NS_ORCH24_SUMMARY',json.dumps({k:v for k,v in result.items() if k not in ('best_by_case','obligations')}),flush=True)
    return result


def main():
    if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(100000)
    nonlinear.check_symbols()
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--prior',type=Path);p.add_argument('--migrate-v23',action='store_true')
    p.add_argument('--steps',type=int,default=48);p.add_argument('--budget-seconds',type=float,default=90)
    p.add_argument('--policy',choices=('adaptive','fixed'),default='adaptive');p.add_argument('--benchmark',action='store_true')
    a=p.parse_args();require(1<=a.steps<=256 and 1<=a.budget_seconds<=3600,'invalid budget')
    require(not a.migrate_v23 or a.prior is not None,'migration requires explicit checkpoint')
    if a.benchmark:
        require(a.prior is None and not a.migrate_v23,'paired benchmark starts from identical original descriptors')
        a.out.mkdir(parents=True,exist_ok=False)
        results={policy:run(a.out/policy,a.steps,a.budget_seconds,policy) for policy in ('fixed','adaptive')}
        require(results['fixed']['operator_sha256']==results['adaptive']['operator_sha256'],'paired source drift')
        report=dict(schema='DRNAS_NS_AUTONOMY24_PAIRED',design='same reviewed operators, seeds, iteration cap and wall allowance; fixed FIFO vs learned utility',
                    holdout=False,claim='development comparison, not blind generalization evidence',
                    results=results,universal_regularity='UNKNOWN')
        g.dump(a.out/'comparison.json',report)
    else:run(a.out,a.steps,a.budget_seconds,a.policy,a.prior,a.migrate_v23)

if __name__=='__main__':main()
