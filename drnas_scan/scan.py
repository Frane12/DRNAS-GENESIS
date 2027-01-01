"""One strict certificate per denominator, in descending order."""
import argparse
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from datetime import datetime, timezone

from picard import build
from slabs import make, S
from residual_cache import read_bounds, N, T, HERE, DIGEST
from direction import prepare, load
from replay import solve
from check_matrix import check


def save(path, data):
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(data, ensure_ascii=False, indent=2)+'\n')
    tmp.replace(path)


def passes(e, threshold):
    return (e['PASS'] is True and e['entry'] == e['X']+e['E']
            and 0 <= e['entry'] < threshold)


def certify(folder, den, radius, v, table, exe):
    stem = str(folder / 'bounds')
    make(v, N, T, stem+'.jsonl', den=den, residual_table=table)
    meta, rows = load(stem)
    assert meta['den'] == den and meta['N'] == N and meta['T'] == T
    assert all(set(r[1]) == set('6789') | {'10'} for r in rows)
    prepare(stem, exe)
    check(stem)
    traces = []
    for r in sorted({0, 1000, 2500, 3000, radius}):
        for c in (385,500):
            a = solve(stem, channel=1, C=c, micro=r)
            assert a['den'] == den and a['threshold'] == 100*S//c
            for j, eta, beta, rate, _, E, tail in a['trace']:
                assert 0<beta and 0<=tail<=rate<N*S and 0<=E<eta
            for e in a['ends']:
                assert e['j']<=len(a['trace']) and e['E']==a['trace'][e['j']-1][5]
                assert e['PASS']==passes(e,a['threshold'])
            traces.append(a)
    save(folder/'traces.json', traces)
    # Strict entry at any checked endpoint suffices. Later bounds cannot undo it.
    def first(a):
        return next((e for e in a['ends'] if passes(e,a['threshold'])),None)
    primary=next(a for a in traces if a['r0_micro']==radius and a['C_milli']==385)
    hit=first(primary)
    return dict(den=den, status='PASS' if hit else 'UNKNOWN', entry=hit,
                checked_steps=len(primary['trace']), threshold=primary['threshold'],
                reason=None if hit else primary['stop'] or 'threshold',
                tested_radii_micro=[a['r0_micro'] for a in traces if a['C_milli']==385 and first(a)],
                basic_pass=any(first(a) for a in traces if a['C_milli']==500 and a['r0_micro']==radius))


def descend(root, start, radius, attempt):
    state = dict(start=start, radius_micro=radius, scale=S, picard=5, residual_sha256=DIGEST,
                 last_pass=None, status='RUNNING', steps=[])
    for d in range(start,0,-1):
        folder=root/f'd{d}'
        folder.mkdir()
        state['current']=d
        save(root/'status.json',state)
        print(f'Checking 1/{d}',flush=True)
        try:
            result=attempt(folder,d)
            if result['den']!=d or result['status'] not in ('PASS','UNKNOWN'):
                raise ValueError('Unexpected verdict')
            if result['status']=='PASS':
                if result['threshold']!=20*S//77 or not passes(result['entry'],result['threshold']):
                    raise ValueError('Invalid PASS')
        except Exception as exc:
            state.update(status='ERROR',error=f'{type(exc).__name__}: {exc}')
            save(root/'status.json',state)
            raise
        state['steps'].append(result)
        save(folder/'verdict.json',result)
        print(f"1/{d} {result['status']}",flush=True)
        if result['status']=='PASS':
            state['last_pass']=d
            save(root/'last_pass.json',result)
            if d==1:state['status']='COMPLETE'
        else:
            state['status']='STOPPED'
        save(root/'status.json',state)
        if state['status']!='RUNNING':break
    return state


def summary(state):
    last=state['last_pass']
    lines=['## DRNAS · Picard 5','',f"Last PASS — {'1/'+str(last) if last else 'none'}",
           '',f"Required initial radius in millionths — {state['radius_micro']}",'',
           '|Amplitude|Result|First verified T|Passing radii in millionths|',
           '|---|---|---|---|']
    for row in state['steps']:
        t=(row['entry'] or {}).get('T','—')
        radii=', '.join(map(str,row['tested_radii_micro'])) or '—'
        lines.append(f"|1/{row['den']}|{row['status']}|{t}|{radii}|")
    lines+=['','UNKNOWN means the estimate was insufficient. It does not imply singularity.']
    return '\n'.join(lines)+'\n'


def main():
    if not __debug__:raise SystemExit('Run Python without -O')
    ap=argparse.ArgumentParser()
    ap.add_argument('--start',type=int,default=7)
    ap.add_argument('--radius-micro',type=int,default=0)
    ap.add_argument('--output',type=Path,default=Path('runs'))
    args=ap.parse_args()
    if args.start<1 or not 0<=args.radius_micro<=100000:
        ap.error('Use a positive starting denominator and radius in 0..100000 millionths')
    root=args.output.resolve()/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S.%fZ')
    root.mkdir(parents=True)
    print(root,flush=True)
    table=read_bounds()
    v=build()
    with TemporaryDirectory() as work:
        exe=str(Path(work)/'gram')
        subprocess.run(['sh','compile.sh',exe],cwd=HERE,check=True)
        state=descend(root,args.start,args.radius_micro,
                      lambda f,d:certify(f,d,args.radius_micro,v,table,exe))
    md=summary(state)
    print(md)
    (root/'summary.md').write_text(md)
    if os.environ.get('GITHUB_STEP_SUMMARY'):
        with open(os.environ['GITHUB_STEP_SUMMARY'],'a') as f:f.write(md)

if __name__=='__main__': main()
