"""One bounded research pass or a read-only replay. Launched by runner with a process deadline."""
from concurrent.futures import ProcessPoolExecutor
from contextlib import contextmanager
import fcntl
import os
from pathlib import Path
import sys

for name in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[name]='1'
HERE = Path(__file__).resolve().parent
MODULE = HERE.parents[3]/'runtime/core/integration/fluid3d/simultaneous'
sys.path.insert(0,str(MODULE.parent.parent))
import numpy as np
import scipy
from fluid3d.simultaneous import SCHEMA, experiment, genesis, rational
from fluid3d.simultaneous.experiments import (CONTROL,BLIND,BETA,CAUTION,QUESTIONS,candidates,screen)
from fluid3d.simultaneous.flow import need
from fluid3d.simultaneous.store import digest,sha,read,save

BASE = HERE.parent/'sustavi_4_0/systems_adversarial/JOJO_SIMULTANEOUS_3DNS_LEDGER.md'
PROOF = HERE/'SIMULTANEOUS_THEOREM.md'
MODEL = HERE/'replays/0.41.27/frozen.json'
BASE_HASH = '2a6a965742002a602197cdde55983a38b1680a5e1f1de987dbb0bb2171e79208'
PROOF_HASH = '1d742a45b86eebe103de64ee0600fc9c0b914bf8e58a78fb5e64fecc884e55da'
MODEL_HASH = 'b399bda0f1809e34633874111debdf490c8a376b796977b526c3da31ce173900'
ORDER = ('recross','refeed','direction','ladder','repeat')


def binding():
    need((sha(BASE),sha(PROOF),sha(MODEL))==(BASE_HASH,PROOF_HASH,MODEL_HASH),'changed premise or model')
    need(read(MODEL)['models']['slope']['weights']==[BETA],'unfrozen coefficient')
    return dict(schema=SCHEMA,worker=sha(Path(__file__)),
                modules={p.name:sha(p) for p in sorted(MODULE.glob('*.py'))},
                base=BASE_HASH,proof=PROOF_HASH,model=MODEL_HASH,
                numpy=np.__version__,scipy=scipy.__version__,python=sys.version.split()[0])


@contextmanager
def lock(folder):
    folder.mkdir(parents=True,exist_ok=True)
    with (folder/'.lock').open('a') as f:
        fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
        yield


def immutable(path,data,replay):
    if path.exists():
        need(digest(read(path))==digest(data),'inconsistent '+path.name)
    else:
        need(not replay,'missing '+path.name)
        save(path,data)


def policy(index,target,source):
    need(not {s['family'] for s in BLIND}&{'unmix','polarized','jet'},'family leakage')
    return dict(index=index,target=target,source=source,questions=QUESTIONS,
                proposal='test universal prohibitions with signed, matched trajectories',
                blind=BLIND,candidates=list(candidates(index)),recross_control=CONTROL,
                selection=dict(coefficient=BETA,baseline='R0',first='R0',
                    measures=['one_step','free_Z','free_rate'],families='all untouched',
                    rule='positive gains beyond paired spread on all measures and all controls',
                    tail=CAUTION))


def choose(rows,target):
    # A warning is preserved even if all the preliminary challengers are underresolved.
    clean = [r for r in rows if r['tail']<=CAUTION]
    return max(clean or rows,key=lambda x:x['scores'][target])['spec']


def register(results,prior,selection):
    mechanisms = {} if prior is None else dict(prior['mechanisms'])
    for key in ORDER:
        clean = [k for k,r in results.items() if r['status']=='PASS' and key in r['witnesses']]
        pending = [k for k,r in results.items() if r['status']=='REFINE' and key in r['witnesses']]
        previous = mechanisms.get(key,{})
        if previous.get('status')=='REFUTED':
            continue
        mechanisms[key] = dict(predicate=QUESTIONS[key],status='REFUTED' if clean else
                ('REFINE' if pending else 'OPEN'),witnesses={k:results[k]['receipt']['ledger'] for k in clean},
                needs_refinement=pending,round=selection['index'])
    next_link = next((k for k in ORDER if mechanisms[k]['status']!='REFUTED'),None)
    blind = [results[k['family']] for k in BLIND]
    grade = all(r['status']=='PASS' and r['forecast']['beats_baseline'] for r in blind)
    return dict(mechanisms=mechanisms,next_link=next_link,scope='sampled periodic Galerkin controls only',
                active_model='slope' if grade else 'R0',fallback='R0',
                model_scope='predeclared transfer families and tested horizons only',
                numerical='PASS' if all(r['status']=='PASS' for r in results.values()) else 'REFINE',
                classes={k:dict(initial=r['receipt']['spec'],status=r['status'],
                    ledger=r['receipt']['ledger'],limits=r['flags']) for k,r in results.items()},
                R3='conditional fixed-shell and series bounds only',regularity_all_data='OPEN',
                proof_memory=False,verified_new_global_claims=[])


def one_round(root,source,index,prior,pool,replay):
    here = root/f'round-{index:04}'
    target = prior['next_link'] if prior else ORDER[0]
    need(target in QUESTIONS,'no unanswered mechanism in this finite design')
    selection = policy(index,target,source)
    immutable(here/'frozen.json',selection,replay)
    path = here/'screen.json'
    if path.exists():
        rows = read(path)
    else:
        need(not replay,'missing adversaries')
        rows = list(pool.map(screen,selection['candidates']))
        save(path,rows)
    need([r['spec'] for r in rows]==selection['candidates'],'changed search design')
    challenger = choose(rows,target)
    jobs = {'control':CONTROL,'opponent':challenger,**{s['family']:s for s in BLIND}}
    results,operations = {},{}
    for name,spec in jobs.items():
        folder = root/'cases'/digest(dict(spec=spec,source=source))
        if replay:
            results[name] = experiment.audit(folder,spec,source)
            operations[name] = 'cached'
        else:
            operations[name],results[name] = experiment.solve(pool,folder,spec,source,target)
    all_results = dict(results)
    if prior:
        # New rounds keep prior counterexamples and their immutable ledger identities.
        need(prior['regularity_all_data']=='OPEN','invalid registry')
    registry = register(all_results,prior,selection)
    summary = dict(source=source,index=index,target=target,search=sha(path),chosen=challenger,
                   prior=digest(prior) if prior else None,plan=sha(here/'frozen.json'),
                   results=results,registry=registry)
    immutable(here/'result.json',summary,replay)
    return registry,summary,operations


def verify_premises(root,replay):
    cert = genesis.certificate(BASE_HASH,PROOF_HASH)
    immutable(root/'bounds.json',cert,replay)
    return rational.verify(read(root/'bounds.json'),BASE_HASH,PROOF_HASH)


def workflow(root,mode):
    need(mode in ('run','next','audit'),'invalid research mode')
    sources = binding()
    source = digest(sources)
    replay = mode=='audit'
    immutable(root/'source.json',sources,replay)
    theory = verify_premises(root,replay)
    head = root/'head.json'
    previous = read(head) if head.exists() else None
    if replay:
        need(previous is not None,'missing head')
    index = previous['index'] if previous else 0
    need(type(index) is int and index>=0,'invalid record')
    if mode=='next' and previous:
        index += 1
    registry = None
    with ProcessPoolExecutor(max_workers=3) as pool:
        for i in range(index+1):
            old = replay or i<index or (previous and i==previous['index'])
            registry,summary,operations = one_round(root,source,i,registry,pool,old)
            if previous and i==previous['index']:
                need(previous['result']==digest(summary),'head mismatch')
    need(binding()==sources,'source changed during research')
    if not replay:
        save(head,dict(index=index,result=digest(summary)))
    return dict(schema=SCHEMA,source=source,root=str(root),index=index,operations=operations,
                target=summary['target'],registry=registry,analytic_audit=theory,
                result=digest(summary),bounds=sha(root/'bounds.json'))


def main():
    mode,location,*output = sys.argv[1:]
    root = Path(location).resolve()
    if mode!='audit':
        root = root/digest(binding())
        with lock(root):
            result = workflow(root,mode)
    else:
        result = workflow(root,mode)
    if output:
        save(Path(output[0]),result)
    print(result['registry']['numerical'],result['target'],result['registry']['next_link'],
          'GLOBAL REGULARITY OPEN',flush=True)


if __name__=='__main__':
    main()
