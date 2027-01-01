"""Finite, feedback-driven experiment plan."""
from fractions import Fraction as Q
import math
from common import require, read, save, nhc
from capture_run import compute, analyse
from finite import select,samples,query
import discovery_run
import theory
import physics_first
from fluid3d import nemesis as joint_nemesis
from shell_balance import TAIL_LIMIT, ADV_LIMIT, VISC_LIMIT, BALANCE_LIMIT

def valid(cfg):
    def iv(x,a,b):
        return type(x)==int and a<=x<=b
    def pos(t,a,b):
        return type(t) in (float,int) and math.isfinite(t) and a<=t<=b
    def rat(x):
        return type(x)==str and len(x)<=24 and 0<Q(x)<=4
    require(set(cfg)-{'nemesis_policy','probe_budget'}==set('shapes barriers grid steps T K snapshots bridge stress refinements'.split()),'config keys')
    require(cfg.get('nemesis_policy',physics_first.POLICY['schema'])==physics_first.POLICY['schema'],'unsupported NEMESIS policy')
    require(1<=len(cfg['shapes'])<=16 and all(rat(x) for x in cfg['shapes']),'shapes')
    ls=cfg['barriers']
    require(1<=len(ls)<=12 and all(iv(x,0,10**9) for x in ls) and ls==sorted(set(ls)),'barriers')
    g=cfg['grid']
    require(len(g)==2 and g[0]<g[1] and all(iv(n,12,96) and n%2==0 for n in g),'grid')
    require(iv(cfg.get('probe_budget', 0),0,7),'probe budget')
    require(iv(cfg['steps'],2,10000) and pos(cfg['T'],1e-5,30) and
            cfg['K'] in (2,4,6,8,10,12) and iv(cfg['snapshots'],0,12) and
            iv(cfg['refinements'],0,3),'budget')
    require(not cfg.get('probe_budget') or (g[0]<=24 and cfg['T']/cfg['steps']<=.05),
            'discovery grid or step too large')
    require(1<=len(cfg['bridge'])<=16 and len(cfg['stress'])<=16,'tasks')
    for s in cfg['bridge']:
        require(set(s)-{'weighted'}=={'d','amp','h','nu','order'} and type(s.get('weighted',False))==bool and iv(s['order'],1,4)
                and all(rat(s[k]) for k in ('d','amp','nu','h')),'bridge')
    for s in cfg['stress']:
        require(set(s)<={'case','n','nu','T','steps','seed','amplitude'} and
                s['case'] in ('tg','mixed','random','recovery') and iv(s['n'],12,96)
                and s['n']%2==0 and iv(s['steps'],2,10000) and rat(s['nu']) and
                pos(s['T'],1e-5,30) and pos(s.get('amplitude',1),1e-4,10)
                and iv(s.get('seed',17),0,2**32-1),'stress')
        if s['case']=='recovery':
            require(2<=s.get('seed',17)<s['n']/3 and s.get('amplitude',1)==1,'recovery parameters')

def make_plan(cfg,jet,queries,t):
    n,n2=cfg['grid']
    k=cfg['steps']
    spec=dict(case='jet',d=jet['d'],nu=jet['nu'],T=cfg['T'],n=n,steps=k)
    todo={'coarse':spec,'half_dt':dict(spec,steps=2*k),
          'fine':dict(spec,n=n2,steps=2*k,snapshots=cfg['snapshots'])}
    for control in ('beltrami','shear'):
        todo[control]=dict(case=control,n=n,nu='1/10',steps=k,T=cfg['T'])
    for query in reversed(queries[:-2]):
        if query['selected'] is not None:
            row=t['catalog'][query['selected']]
            todo['interior']=dict(spec,n=n2,steps=2*k,nu=row['nu'],d=row['d'])
            break
    for i,job in enumerate(cfg['stress']):
        todo['stress_'+str(i)]=job
    return todo

def lead(streams):
    """First common NEMESIS signal on aligned CAPTURE rows, pending replication."""
    margin=physics_first.POLICY['witness_margin']
    base=streams[0]
    aligned=[]
    for rows in streams:
        stride,rest=divmod(len(rows)-1,len(base)-1)
        require(not rest and stride>=1,'unaligned screening grids')
        aligned.append(rows[::stride])
    before=None
    for group in zip(*aligned):
        row=group[0]
        require(all(abs(r['t']-row['t'])<1e-10 for r in group),'screen time mismatch')
        if any(r['warning'] for r in group):
            continue
        if all(r['H'] < -margin for r in group):
            before=row['t']
            for k in sorted(row['bands'],key=int):
                bands=[r['bands'][k] for r in group]
                if all(b['active'] and b['netZ']>margin for b in bands):
                    return dict(kind='REFEED',t=before,K=int(k),min_netZ=min(b['netZ'] for b in bands))
        if before is not None and all(r['H']>margin for r in group):
            return dict(kind='RECOVERY',start=before,t=row['t'],min_H=min(r['H'] for r in group))
    return None

def screen(folder,reports,iteration,replay):
    cases=[]
    for name in sorted(reports):
        if not name.startswith('stress_') or name.endswith(('_space','_time')):
            continue
        names=[name]+[name+s for s in ('_time','_space') if name+s in reports]
        if len(names)==3:
            continue
        clean=all(not reports[x]['warning'] and
                  reports[x]['physics_first']['status']=='SAME_FIELD_CHECKED' for x in names)
        signal=lead([read_stream(folder/x) for x in names]) if clean else None
        cases.append(dict(case=name,checked=names,clean=clean,signal=signal))
    if not cases:
        return None
    result=query(folder/'logic',f'refine_{iteration}',[c['clean'] for c in cases],
                 [c['signal'] is not None for c in cases],
                 'Clean incomplete stress controls with common sampled recovery or refeeding',replay)
    return dict(cases=cases,query=result,proof=False)

def concerns(report):
    """Measured value and limit for each independent numerical diagnostic."""
    values = {'max_tail': (report['max_tail'], TAIL_LIMIT, 'space'),
              'B_identity_error': (report['B_identity_error'], BALANCE_LIMIT, 'time'),
              'F_H_ledger_error': (report.get('F_H_ledger_error', 0.), BALANCE_LIMIT, 'time')}
    ledger = report.get('shell_balance')
    if ledger:
        values.update(cfl_adv=(ledger['max_adv'], ADV_LIMIT, 'time'),
                      cfl_visc=(ledger['max_visc'], VISC_LIMIT, 'time'),
                      shell_error=(ledger['worst']['error'], BALANCE_LIMIT, 'time'))
    return values


def trial(j, axis):
    if axis=='time':
        return dict(j,steps=2*j['steps']) if j['steps']<=5000 else None
    if j['n']>88:
        return None
    spec=dict(j,n=j['n']+8)
    # Exact maximum |k|² on this dealiased grid. Do not incur an avoidable
    # viscous CFL violation at the unchanged time step.
    qmax=3*((spec['n']-1)//3)**2
    if 'nu' in j and float(Q(j['nu']))*j['T']*qmax/j['steps']>VISC_LIMIT:
        return None
    return spec


def choose(todo, reports, targets=(), explore=True):
    """Prioritize stability, resolution, finite witnesses and then exploration."""
    options=[]
    for name,r in reports.items():
        if not name.startswith('stress_') or name.endswith(('_space','_time')):
            continue
        j=todo[name]
        warning=set(r['warning'])
        values=concerns(r)
        axes={}
        for metric,(value,limit,axis) in values.items():
            if value>limit:
                # A finer mesh can further raise both CFL numbers.
                priority=5 if metric.startswith('cfl_') else 4
                axes[axis]=max(axes.get(axis,(0,)),(priority,value/limit,metric))
        if 'STEP_WARNING' in warning:
            axes.setdefault('time',(5,1.,'STEP_WARNING'))
        if warning & {'QUADRATURE_WARNING','ENERGY_LEDGER_WARNING','SHELL_BALANCE_WARNING'}:
            axes.setdefault('time',(4,1.,'TIME_BALANCE'))
        if 'TAIL_WARNING' in warning or ('SCALE_WARNING' in warning and
                not r.get('shell_balance') and 'STEP_WARNING' not in warning):
            axes.setdefault('space',(4,1.,'TAIL_WARNING'))
        if r['max_tail']>.01:
            axes.setdefault('space',(3,1.,'TAIL_PRECAUTION'))
        if name in targets and not warning and set(axes)=={'space'} and axes['space'][0]==3:
            axes['time']=(2,1.,'SAT_CONTROL')
        if not axes and (name in targets or explore):
            priority=1
            if name in targets:
                priority=2.5 if any(name+s in todo for s in ('_time','_space')) else 2
            reason='SAT_CONTROL' if name in targets else 'EXPLORATION'
            axes=dict.fromkeys(('time','space'),(priority,1.,reason))
        for axis,(priority,severity,reason) in axes.items():
            key=name+'_'+axis
            if key in todo:
                continue
            if axis=='space' and axes.get('time',(0,))[0]==5:
                continue
            spec=trial(j,axis)
            if not spec or spec in todo.values():
                continue
            cost=spec['steps']*spec['n']**3*math.log2(spec['n'])
            options.append((priority,severity,math.log1p(r['Z_max_factor'])/cost,key,spec,reason))
    if not options:
        return {},None
    _,_,_,key,spec,reason=max(options,key=lambda x:x[:4])
    return {key:spec},reason


def refine(todo,reports,targets=()):
    return choose(todo,reports,targets)[0]


def response(parent, child, task, axis):
    """A smaller deviation can still exceed the target or shift another quantity."""
    before, after = concerns(parent), concerns(child)
    metric = 'max_tail' if axis=='space' else 'B_identity_error'
    exceeded = [k for k,(v,limit,a) in before.items() if a==axis and v>limit]
    if exceeded:
        metric=max(exceeded,key=lambda k: (k.startswith('cfl_'),before[k][0]/before[k][1]))
    start, limit, _ = before[metric]
    end = after[metric][0]
    remaining = [k for k,(v,bound,_) in after.items() if v>bound]
    introduced = [k for k in remaining if before[k][0]<=before[k][1]]
    state = 'NEW_VIOLATION' if introduced else (
        'UNRESOLVED' if remaining or child['warning'] else 'WITHIN_LIMITS')
    return dict(task=task,axis=axis,metric=metric,before=start,after=end,limit=limit,
                outcome='IMPROVED' if end<.8*start else 'NO_GAIN',state=state,
                remaining=remaining,introduced=introduced,warning=child['warning'])


def feedback(todo,reports,screening=None):
    """Deterministic evidence ledger; no promotion to proof memory."""
    history=[]
    for name in sorted(reports):
        if not name.endswith(('_space','_time')):
            continue
        parent,axis=name.rsplit('_',1)
        if parent in reports:
            history.append(response(reports[parent],reports[name],name,axis))
    targets=[]
    if screening:
        targets=[screening['cases'][i]['case'] for i in screening['query']['indices']]
    next_task,reason=choose(todo,reports,targets,explore=screening is None)
    # Once independent controls have had their turn, continue a profitable
    # correction only while its own target remains unmet. Keep descendants
    # separate from the independent controls used for NEMESIS classification.
    if not next_task:
        for attempt in history:
            name,axis=attempt['task'],attempt['axis']
            if (attempt['outcome']!='IMPROVED' or attempt['after']<=attempt['limit']
                    or attempt['introduced'] or name+'_'+axis in todo):
                continue
            if axis=='space' and 'STEP_WARNING' in reports[name]['warning']:
                continue
            spec=trial(todo[name],axis)
            if spec and spec not in todo.values():
                next_task={name+'_'+axis:spec}
                reason='RESIDUAL_'+attempt['metric']
                break
    if next_task:
        decision='CONTINUE_CORRECTION' if reason.startswith('RESIDUAL_') else 'REFINE_UNTRIED_AXIS'
    elif targets or any(r['warning'] for k,r in reports.items()
                        if k.startswith('stress_') and not any(k+s in reports for s in ('_time','_space'))):
        decision='STOP_UNRESOLVED'
    else:
        decision='STOP_NO_PENDING_CONTROL'
    return dict(scope='RESEARCH_ONLY',attempts=history,reason=reason,
                next_task=next_task,screening=screening,targets=targets,decision=decision)


def read_stream(p):
    rows=[nhc.strict_json(x) for x in (p/'scale_stream.jsonl').read_text().splitlines()]
    return rows

def compare(p,q):
    a=read_stream(p)
    b=read_stream(q)
    stride,rest=divmod(len(b)-1,len(a)-1)
    require(not rest and stride>=1,'unaligned grids')
    pairs=list(zip(a,b[::stride]))
    require(all(abs(x['t']-y['t'])<1e-10 for x,y in pairs),'time mismatch')
    return {k:max(abs(x[k]-y[k]) for x,y in pairs) for k in ['Z','omega_max','H','G','P','D']}

def stages(cfg,folder,replay=False):
    valid(cfg)
    checks=folder/'logic'
    if not replay: checks.mkdir()
    t=theory.run(cfg)
    if not replay: save(folder/'theory.json',t)
    else:
        stored=read(folder/'theory.json')
        theory.audit(stored)
        require(nhc.digest(stored)==nhc.digest(t),'theory changed')
    queries,jet=select(checks,t,cfg,replay)
    todo=make_plan(cfg,jet,queries,t)
    reports={}
    decisions=[]
    def execute(key,spec):
        require(key not in reports, 'repeated trajectory')
        path=folder/key
        if replay:
            require(read(path/'spec.json')==spec,'plan changed')
            reports[key]=analyse(path,replay=True)
        else:
            print('CAPTURE',key,spec,flush=True)
            reports[key]=compute(path,spec)
            print('Zmax/Z0',reports[key]['Z_max_factor'],reports[key]['warning'],flush=True)
            save(folder/'progress.json',reports)
        if key not in todo:
            todo[key]=spec

    for i in range(cfg['refinements']+1):
        for key,spec in todo.items():
            if key not in reports:
                execute(key,spec)
        screening=screen(folder,reports,i,replay)
        decision=feedback(todo,reports,screening)
        decision['scheduled']=bool(decision['next_task']) and i<cfg['refinements']
        if decision['next_task'] and not decision['scheduled']:
            decision['decision']='STOP_BUDGET'
        decisions.append(decision)
        if not decision['scheduled']:
            break
        todo.update(decision['next_task'])
    discovery=discovery_run.run(folder,todo,reports,cfg.get('probe_budget',0),execute,trial,replay)
    pairs={'time':compare(folder/'coarse',folder/'half_dt'),
           'space':compare(folder/'half_dt',folder/'fine')}
    for key in todo:
        if key.endswith(('_space','_time')):
            pairs[key]=compare(folder/key.rsplit('_',1)[0],folder/key)
    rows=read_stream(folder/'fine')
    ids=list(range(0,len(rows),math.ceil(len(rows)/256)))
    obs=samples(checks,[rows[k] for k in ids],cfg['K'],replay)
    events=[rows[ids[i]]['t'] for i in obs['indices']]
    classification=physics_first.candidates(folder,todo,reports,pairs,queries,t)
    joint = joint_nemesis.challenge(todo, reports,
             lambda name:read(folder/name/'physics_first.json'), physics_first.initial_match)
    return dict(discovery=discovery,fluid3d=joint, nemesis_physics_first=classification,regularity_all_data='OPEN',scope='unforced incompressible periodic T3',
                jet=jet,queries=queries,observed=obs,observed_times=events,
                sample_indices=ids,comparisons=pairs,reports=reports,adaptive_history=decisions)
