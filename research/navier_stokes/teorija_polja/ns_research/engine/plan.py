"""Finite, feedback-driven experiment plan."""
from fractions import Fraction as Q
import math
from common import require, read, save, nhc
from capture_run import compute, analyse
from finite import select,samples,query
import theory
import physics_first

def valid(cfg):
    def iv(x,a,b):
        return type(x)==int and a<=x<=b
    def pos(t,a,b):
        return type(t) in (float,int) and math.isfinite(t) and a<=t<=b
    def rat(x):
        return type(x)==str and len(x)<=24 and 0<Q(x)<=4
    require(set(cfg)-{'nemesis_policy'}==set('shapes barriers grid steps T K snapshots bridge stress refinements'.split()),'config keys')
    require(cfg.get('nemesis_policy',physics_first.POLICY['schema'])==physics_first.POLICY['schema'],'unsupported NEMESIS policy')
    require(1<=len(cfg['shapes'])<=16 and all(rat(x) for x in cfg['shapes']),'shapes')
    ls=cfg['barriers']
    require(1<=len(ls)<=12 and all(iv(x,0,10**9) for x in ls) and ls==sorted(set(ls)),'barriers')
    g=cfg['grid']
    require(len(g)==2 and g[0]<g[1] and all(iv(n,12,96) and n%2==0 for n in g),'grid')
    require(iv(cfg['steps'],2,10000) and pos(cfg['T'],1e-5,30) and
            cfg['K'] in (2,4,6,8,10,12) and iv(cfg['snapshots'],0,12) and
            iv(cfg['refinements'],0,3),'budget')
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

def refine(todo,reports,targets=()):
    """Choose one unresolved axis; never change N and dt together.
    Ranking is a deterministic research heuristic, not a proof score.
    """
    options=[]
    for name,r in reports.items():
        if not name.startswith('stress_'):
            continue
        j=todo[name]
        # Only original cases; paired refinements share the original input.
        if name.endswith(('_space','_time')):
            continue
        warning=set(r['warning'])
        axes=[]
        if 'SCALE_WARNING' in warning or r['max_tail']>0.01:
            axes.append(('space',3))
        if 'QUADRATURE_WARNING' in warning or r['B_identity_error']>1e-3:
            axes.append(('time',3))
        if not axes:
            # A second control can confirm or eliminate the first signal.
            priority=1
            if name in targets:
                priority=2
                if any(name+s in todo for s in ('_time','_space')):
                    priority=2.5
            axes=[('time',priority),('space',priority)]
        for axis,priority in axes:
            key=name+'_'+axis
            if key in todo:
                continue
            if axis=='space':
                if j['n']>88: continue
                spec=dict(j,n=j['n']+8)
            else:
                if j['steps']>5000: continue
                spec=dict(j,steps=2*j['steps'])
            if any(spec==old for old in todo.values()):
                continue
            # FFT work proxy, not measured runtime.
            cost=spec['steps']*spec['n']**3*math.log2(spec['n'])
            options.append((priority, math.log1p(r['Z_max_factor'])/cost,key,spec))
    if not options: return {}
    _,_,key,spec=max(options,key=lambda x:x[:3])
    return {key:spec}

def feedback(todo,reports,screening=None):
    """Deterministic evidence ledger; no promotion to proof memory."""
    history=[]
    for name in sorted(reports):
        if not name.endswith(('_space','_time')):
            continue
        parent,axis=name.rsplit('_',1)
        if parent not in reports:
            continue
        field='max_tail' if axis=='space' else 'B_identity_error'
        before=reports[parent][field]
        after=reports[name][field]
        history.append(dict(task=name,axis=axis,metric=field,before=before,after=after,
                            outcome='IMPROVED' if after<0.8*before else 'NO_GAIN'))
    targets=[]
    if screening:
        targets=[screening['cases'][i]['case'] for i in screening['query']['indices']]
    next_task=refine(todo,reports,targets)
    return dict(scope='RESEARCH_ONLY',attempts=history,
                next_task=next_task,screening=screening,targets=targets,
                decision='REFINE_UNTRIED_AXIS' if next_task else 'STOP_NO_UNTRIED_AXIS')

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
    for i in range(cfg['refinements']+1):
        for key,spec in todo.items():
            if key in reports: continue
            path=folder/key
            if replay:
                require(read(path/'spec.json')==spec,'plan changed')
                reports[key]=analyse(path,replay=True)
            else:
                print('CAPTURE',key,spec,flush=True)
                reports[key]=compute(path,spec)
                print('Zmax/Z0',reports[key]['Z_max_factor'],reports[key]['warning'],flush=True)
                save(folder/'progress.json',reports)
        screening=screen(folder,reports,i,replay)
        decision=feedback(todo,reports,screening)
        decision['scheduled']=bool(decision['next_task']) and i<cfg['refinements']
        decisions.append(decision)
        if not decision['scheduled']:
            break
        todo.update(decision['next_task'])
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
    return dict(nemesis_physics_first=classification,regularity_all_data='OPEN',scope='unforced incompressible periodic T3',
                jet=jet,queries=queries,observed=obs,observed_times=events,
                sample_indices=ids,comparisons=pairs,reports=reports,adaptive_history=decisions)
