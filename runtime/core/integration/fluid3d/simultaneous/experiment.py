"""One ledger per physical design. Only unresolved blocks can enter the solver."""
import shutil
import numpy as np
from . import SCHEMA,CUTS,CHANNELS
from . import check,jojo,lane
from .experiments import ROLES,setup,forecast
from .flow import Stage,need
from .local import detail
from .store import arrays,sha,digest,read,save


def spatial(folder,spec,role,indices):
    shape,h,last = lane.plan(spec,role)
    g,_ = setup(spec,shape)
    stride = 2 if role=='time' else 1
    out = {}
    for i in indices:
        key = str(i)
        path = folder/f'local-{i}.json.gz'
        if path.exists():
            out[key] = read(path)
            continue
        a,*markers = lane.node(folder,i*stride)
        state = Stage(g,a,spec['nu'])
        frame = detail(state,markers)
        frame['checks'].update(rotation=check.rotation(state),advective=check.independent(state))
        save(path,frame)
        out[key] = frame
    return out


def evaluate(spec,lanes,local,indices,windows,free,target):
    grids = {r:setup(spec,lane.plan(spec,r)[0])[0] for r in ROLES}
    events = jojo.track(lanes['base'])
    observations = jojo.witnesses(lanes,events)
    need(indices==jojo.windows(lanes,events,observations,target),'critical window selection')
    audit = check.controls(lanes,local,indices,windows,grids,spec['nu'])
    values = jojo.scores(lanes,free)
    return dict(events=events,witnesses=observations,numerical=audit,forecast=values)


def package(folder,spec,source,target,indices,windows,local,lanes,free):
    shape = lane.plan(spec,'base')[0]
    g,a = setup(spec,shape)
    arrays(folder/'initial.npz',coefficients=a,modes=g.modes,lens=g.lens)
    result = evaluate(spec,lanes,local,indices,windows,free,target)
    ledger = dict(schema=SCHEMA,source=source,spec=spec,cuts=CUTS,channels=CHANNELS,
                  target=target,lanes=lanes,local=local,indices=indices,windows=windows,
                  free=free,**result)
    path = folder/'ledger.json.gz'
    save(path,ledger)
    receipt = dict(spec=spec,source=source,ledger=sha(path),initial=sha(folder/'initial.npz'))
    save(folder/'receipt.json',receipt)
    return receipt


def audit(folder,spec,source):
    """No integration on reuse. Reconstruct the controls, events and decisions from the ledger."""
    receipt = read(folder/'receipt.json')
    need(receipt==dict(spec=spec,source=source,ledger=sha(folder/'ledger.json.gz'),
                       initial=sha(folder/'initial.npz')),'evidence digest mismatch')
    d = read(folder/'ledger.json.gz')
    need(d['source']==source and d['schema']==SCHEMA and d['spec']==spec and
         tuple(d['cuts'])==CUTS and tuple(d['channels'])==CHANNELS,'changed design')
    g,a = setup(spec,lane.plan(spec,'base')[0])
    with np.load(folder/'initial.npz',allow_pickle=False) as data:
        need(np.array_equal(a,data['coefficients']) and np.array_equal(g.modes,data['modes'])
             and np.array_equal(g.lens,data['lens']),'different initial field')
    lanes = {r:{k:np.asarray(v) for k,v in lane.items()} for r,lane in d['lanes'].items()}
    # A permutation of axes or missing roles must not disappear behind a scalar total.
    for role,values in lanes.items():
        shape,h,n = lane.plan(spec,role)
        grid,b = setup(spec,shape)
        need(len(values['t'])==n+1 and np.allclose(values['storage'][0],
             Stage(grid,b,spec['nu']).masses,rtol=0,atol=1e-12),'initial tensor or step count')
    result = evaluate(spec,lanes,d['local'],d['indices'],d['windows'],d['free'],d['target'])
    need(digest(result)==digest({k:d[k] for k in result}),'changed numerical conclusion')
    flags = result['numerical']['flags']
    return dict(receipt=receipt,status='REFINE' if flags else 'PASS',flags=flags,
                events=len(result['events']),indices=d['indices'],
                witnesses={k:dict(index=w['index'],t=float(lanes['base']['t'][w['index']]))
                           for k,w in result['witnesses'].items()},forecast=result['forecast'],
                controls={k:dict(max_tail=v['max_tail'],closure=v['closure'],
                    instantaneous_ratio=v['maximum_ratio'],positive_integral=v['positive_integral'],
                    energy_budget=v['energy_budget'],max_local_error=max(max(x.values()) for x in v['local'].values()))
                          for k,v in result['numerical']['lanes'].items()})


def solve(pool,folder,spec,source,target):
    if (folder/'receipt.json').exists():
        return 'cached',audit(folder,spec,source)
    scratch = folder/'partial'
    scratch.mkdir(parents=True,exist_ok=True)
    prior = list(scratch.glob('*/progress.json'))
    free_path = scratch/'prediction.json'
    if not free_path.exists():
        save(free_path,forecast(spec))
    free = read(free_path)
    jobs = {k:pool.submit(lane.run,scratch/k,spec,k,source) for k in ROLES}
    for future in jobs.values():
        future.result()
    lanes = {k:lane.collect(scratch/k) for k in ROLES}
    events = jojo.track(lanes['base'])
    found = jojo.witnesses(lanes,events)
    indices = jojo.windows(lanes,events,found,target)
    jobs = {k:pool.submit(spatial,scratch/k,spec,k,indices) for k in ROLES}
    windows = lane.refine(scratch/'time',spec,indices)
    local = {k:job.result() for k,job in jobs.items()}
    package(folder,spec,source,target,indices,windows,local,lanes,free)
    checked = audit(folder,spec,source)
    # Only transient restart states owned by this case are discarded.
    shutil.rmtree(scratch)
    return 'resumed' if prior else 'new',checked
