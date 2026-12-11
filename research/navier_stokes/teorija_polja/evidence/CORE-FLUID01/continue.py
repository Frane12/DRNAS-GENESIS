#!/usr/bin/env python3
"""One bounded continuation cycle using the existing native Core entry point.

Rechecks stored scalar certificates, then refines the failed GND11 reference
from the SAME original data. At most one new reference is constructed per cycle.
No automatic theorem admission, no schedule, no arbitrary command execution.
"""
import argparse,hashlib,json,os,sys
from fractions import Fraction as Q
from pathlib import Path
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[4]
GENERATORS=(HERE/'build_cases.py',HERE/'gnd11_reference.py')
# Reproduced from the pinned generator, independent of the writable checkpoint.
TASK_SHA256={
 0:'67d4cb15d14108e68304d2d65bffd43805d42f29159928126952348b8f10953b',
 1:'ac9553229bc0e1933ca6112e20f89b1937632f6e1e261c7e2da80c7fd2b214df',
 2:'2d1747488d3cacfb989c0d0f9a3fa06135ae101ea2783ca3165724f8716024d7'}


def checked_task(task,level,digest):
    if digest(task)!=TASK_SHA256[level]:
        raise ValueError('Reference task differs from the pinned original-data family')
    return task


def stalled(cycles):
    if len(cycles)<3:return False
    times=[Q(c['result']['time_covered']) for c in cycles[-3:]]
    return all(b-a<=a/100 for a,b in zip(times,times[1:]))


def write(path,value):
    path.parent.mkdir(parents=True,exist_ok=True)
    temp=path.with_suffix('.tmp');temp.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n');os.replace(temp,path)


# A persisted cursor controls research scheduling only, not a mathematical premise.
# Every reported bound is recomputed/replayed from the same original data.
SPATIAL_LEVELS = (3, 4, 5)


def spatial_cursor(checkpoint):
    if not checkpoint.exists() or checkpoint.stat().st_size>4_000_000:
        return 3
    try:
        value=json.loads(checkpoint.read_text()).get('spatial_cursor',3)
        return value if type(value) is int and value in (*SPATIAL_LEVELS,6) else 3
    except (ValueError,TypeError,AttributeError):
        return 3


def try_spatial(out, checkpoint, summary, controller, budget, execute, digest):
    level=spatial_cursor(checkpoint)
    summary['spatial_cursor']=level
    if level==6:
        summary.update(status='SPATIAL_FAMILY_EXHAUSTED',
                       next_action='DEVELOP_HIGHER_ORDER_OR_NONPERIODIC_ENVELOPE')
        return
    available=budget.left()
    if available<=40:
        summary.update(status='NEXT_SPATIAL_PENDING',next_level=level)
        return
    allocation=min(150,available-35)
    with TemporaryDirectory(prefix='spatial-',dir=out) as folder:
        fresh=Path(folder)/'reference.json'
        try:
            execution=execute([sys.executable,str(HERE/'spatial.py'),str(level),str(fresh)],
                              ROOT,budget.child(allocation),out/f'spatial_{level}.log')
        except TimeoutError:
            summary.update(status='SPATIAL_GENERATOR_TIMEOUT',next_level=level,
                           reason='Bounded spatial trial exceeded its allocated time.')
            if allocation>=90:
                summary['spatial_cursor']=level+1
                summary['next_level']=level+1
            return
        if execution['returncode']!=0 or not fresh.exists():
            raise ValueError('Spatial generator or full-residual verification failed')
        candidate=json.loads(fresh.read_text())
        task=candidate['task']
        # A fresh subprocess checked exact initial data, all mode coefficients,
        # continuity and complete residual; a saved reference is evidence only.
        write(out/'fluid_references'/f'spatial_{level}.json',candidate)
    receipt=controller.run(task,budget.child(min(30,budget.left())))
    result=receipt.get('ns_residual',{})
    outcome=result.get('outcome')
    summary['cycles'].append({'level':level,'method':'SPATIAL_FULL_RESIDUAL',
        'cutoff':candidate['cutoff'],'h':task['segments'][0]['duration'],
        'task_sha256':digest(task),'result':result,'work':receipt['work']})
    if outcome=='CONDITIONAL_ENVELOPE':
        summary.update(status='CONDITIONAL_TARGET_REACHED',spatial_cursor=level)
    elif outcome in ('BOUND_INSUFFICIENT','STEP_LIMIT'):
        baseline=max(Q(c['result']['time_covered']) for c in summary['cycles'][:-1])
        current=Q(result['time_covered'])
        summary.update(status='NEXT_SPATIAL_PENDING' if level<5 else 'SPATIAL_FAMILY_EXHAUSTED',
                       spatial_cursor=level+1,next_level=level+1,
                       spatial_gain=str(current-baseline),
                       next_action='NEXT_SPATIAL_REFERENCE' if level<5 else 'DEVELOP_HIGHER_ORDER_OR_NONPERIODIC_ENVELOPE')
    else:
        summary.update(status='SPATIAL_REPLAY_PENDING',next_level=level)


def main():
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);p.add_argument('--seconds',type=int,default=240)
    args=p.parse_args()
    if not 1<=args.seconds<=600:p.error('seconds must be 1..600')
    out=args.out.resolve();out.mkdir(parents=True,exist_ok=True)
    sys.path.insert(0,str(ROOT/'runtime/core'))
    from integration.ns_checkpoint import worker
    from integration.runtime import Budget,digest,execute
    from integration.controller import Controller
    budget=Budget(args.seconds);controller=Controller(out)
    # Full task family fixed here. This task lock covers reference creation as well.
    family={'id':'CORE-FLUID01-reference-refinement-v1','nu':'1/50','amp':'1/5','T':'1/5','geometry':1}
    summary={'family':family,'continuum_R3':'UNKNOWN','cycles':[],
             'status':'PENDING','open_obligation':'General R3 nonperiodic full residual and continuation remain open.'}
    source_hash=hashlib.sha256(b''.join(x.read_bytes() for x in GENERATORS)).hexdigest()
    try:
        with worker(out,family,'fluid_frontier') as checkpoint:
            if checkpoint is None:
                summary['status']='ANOTHER_WORKER';print(json.dumps(summary));return
            baseline=json.loads((ROOT/'runtime/developer_kit/examples/ns_fluid_frontier.json').read_text())['task']['tasks'][3]
            generated=False
            for level in range(3):
                budget.left()
                path=out/'fluid_references'/f'level_{level}.json'
                if level==0:
                    task=baseline
                elif path.exists():
                    cached=json.loads(path.read_text())
                    if cached.get('generator_sha256')!=source_hash or cached.get('task_sha256')!=digest(cached.get('task')):
                        raise ValueError('Reference cache changed; rebuild explicitly rather than trust it')
                    task=cached['task']
                elif generated:
                    summary.update(status='NEXT_REFERENCE_PENDING',next_level=level);break
                else:
                    # Generator isolated in a process with the same monotonic budget.
                    execute([sys.executable,str(HERE/'refine.py'),str(level),str(path),source_hash],ROOT,budget,out/f'generate_{level}.log')
                    if not path.exists():raise ValueError('Reference generator did not write an output')
                    cached=json.loads(path.read_text());task=cached['task'];generated=True
                checked_task(task,level,digest)
                receipt=controller.run(task,budget.child(min(30,budget.left())))
                result=receipt.get('ns_residual',{})
                summary['cycles'].append({'level':level,'h':task['segments'][0]['duration'],'task_sha256':digest(task),
                                          'result':result,'work':receipt['work']})
                outcome=result.get('outcome')
                if outcome=='CONDITIONAL_ENVELOPE':
                    summary['status']='CONDITIONAL_TARGET_REACHED';break
                if outcome!='BOUND_INSUFFICIENT':
                    summary['status']='PENDING';break
                if stalled(summary['cycles']):
                    summary.update(status='METHOD_STAGNATION',
                        next_action='SHARPEN_SPATIAL_RESIDUAL_OR_IMPLEMENT_VALIDATED_R3_REFERENCE',
                        reason='Two successive refinements improve covered time by at most 1 percent.')
                    # Switch reference families, not just another time halving.
                    try_spatial(out,checkpoint,summary,controller,budget,execute,digest)
                    break
            else:
                summary['status']='METHOD_FAMILY_EXHAUSTED'
                # Exhausting the original levels also triggers spatial search.
                try_spatial(out,checkpoint,summary,controller,budget,execute,digest)
            write(checkpoint,summary)
    except ValueError as exc:
        summary['status']='INVALID_REFERENCE';summary['reason']=str(exc)
    except TimeoutError:
        summary['status']='PENDING';summary['reason']='GLOBAL_TIMEOUT'
    write(out/'fluid_summary.json',summary)
    print(json.dumps(summary,indent=2))
    return 1 if summary['status']=='INVALID_REFERENCE' else 0
if __name__=='__main__':raise SystemExit(main())
