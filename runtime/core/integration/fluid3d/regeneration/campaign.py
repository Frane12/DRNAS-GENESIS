"""One CLI for signed renewal, pressure receivers, adversaries and audit."""
import os
for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[var]='1'
os.environ['OMP_WAIT_POLICY']='PASSIVE'
import gzip,sys,json,fcntl
import numpy as np
from flow import HERE,NS,REPO,REF,SA,LANES,Path,sha,build,prepare,solve,extend
from sample import measure as sample_lane,library
from balance import FORCES,ZONES,measure,table
from geometry import literal,save
from nemesis import trials,crossings,energy_gate,hypotheses
from genesis import analyze
import dense

def sources():
    files=list(HERE.glob('*.py'))+[HERE/'receiver.cpp',REF/'registry.json']
    files+=list(HERE.parent/'concentration'/p for p in
                ('geometry.py','archive.py','evolve.py','moments.cpp'))
    files+=[SA/'dyadic_escape_energy_clock/nemesis_refine/dyad_native.cpp',
            SA/'dyadic_escape_energy_clock/SHA256_DYADIC',SA/'worst_three_axis/ic/opt09.npz']
    return {str(p.relative_to(REPO)):sha(p.read_bytes()) for p in files}

def steps(folder):
    lines=(folder/'trace').read_text().splitlines()
    if not lines[-1].startswith('COMPLETE') or any(l.startswith('REJECT') for l in lines):
        raise ValueError('incomplete history')
    return [list(map(float,l.split()[1:])) for l in lines if l.startswith('STEP ')]

def collect(root,lane,labels,baseline):
    # Anchor within the lane. Also test a single mask frozen across all lanes.
    c='N160x2' if lane=='N160x4' else lane
    pos=np.load(root/'nodes'/c/'state_t040000.npy')[0,2]>0
    book={}
    samples={}
    for folder in ('nodes','dense','extra'):
        source=root/folder/lane
        if not source.exists():continue
        book[folder]=measure(source,labels,pos)
        for f in source.glob('state*.npy'):
            samples[sha(f.read_bytes())]=np.load(f,allow_pickle=False)
    trace=steps(root/'flow'/lane)
    data=dict(book=book,steps=trace,gate=energy_gate(trace))
    if lane=='N160x4':return data,{}
    rows=book['nodes']
    data.update(ledger=table(rows),lag=analyze(rows),adversaries=trials(rows,labels,samples,baseline),
                crossings=crossings(rows,samples,labels))
    if 'extra' in book:
        data['padding']=trials(book['extra'],labels,samples,baseline)
    if 'dense' in book:
        data['match']=json.loads((root/'dense'/lane/'match.json').read_text())
        data['substeps']=steps(root/'dense'/lane)
        seq=sorted([r for r in rows if .4-1e-10<=r['t']<=.5+1e-10]+book['dense'],key=lambda x:x['t'])
        data.update(dense_trials=trials(seq,labels,samples,baseline),
                    dense_crossings=crossings(seq,samples,labels),
                    dense_lag=analyze_window(seq),dense_ledger=window_table(seq))
    # Preserve the exact individual I,m and their five tangents for B.
    # Large scalar grid arrays are never needed by the independent auditor.
    ids=labels['labels']==1
    end=next(r['t'] for r in rows if r['event']==3)
    ions={r['local_sha']:samples[r['local_sha']][:,1:,ids] for group in book.values()
          for r in group if .375-1e-9<=r['t']<=end+1e-9}
    data["tests"]=hypotheses(data)
    return data,ions

def window_table(seq):
    from balance import integral
    return integral([r['derived'] for r in seq if r['t']<=.475+1e-10])

def analyze_window(seq):
    from genesis import envelope
    return envelope([r['derived'] for r in seq if r['t']<=.475+1e-10])

def export(root,base):
    dest=root/'ledger'
    dest.mkdir(exist_ok=True)
    labels=np.load(root/'flow/labels.npz')
    pre=np.load(root/'nodes/N96x1/state_t040000.npy')[0,2]>0
    paths=[]
    panel={}
    for lane in LANES+['N160x4']:
        d,particles=collect(root,lane,labels,pre)
        a=dest/(lane+'.json.gz')
        a.write_bytes(gzip.compress(json.dumps(d,default=literal,separators=(',',':'),allow_nan=False).encode(),mtime=0))
        paths.append(a)
        if particles:
            b=dest/(lane+'.npz')
            np.savez_compressed(b,**particles)
            paths.append(b)
        seq=d['book']['nodes']
        panel[lane]=dict(status='REFINE',end=seq[-1]['t'],tail=seq[-1]['tail'],
                         time=d['gate'],tests=d.get('tests',{}),samples={k:len(v) for k,v in d['book'].items()})
    save(dest/'registry.json',dict(schema='SIGNED_REGENERATION_1',source=sources(),
         origin='fresh' if base.name=='fresh' else 'matched 0.45 fields and labels',
         probe_order=FORCES,zones=ZONES,lanes=panel,files={p.name:sha(p.read_bytes()) for p in paths},
         numerical='REFINE',proof=False,regularity='OPEN',scope='periodic volume means',
         next='bound the positive signed window work on a diverging sequence of energy-clock horizons'))

def run(root,prior):
    root.mkdir(exist_ok=True,parents=True)
    with (root/'.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        receipt=root/'sources.json'
        current=sources()
        if receipt.exists() and json.loads(receipt.read_bytes())!=current:
            raise ValueError('different sources; choose a fresh directory')
        save(receipt,current)
        base=prior/'flow' if (prior/'flow/N96x1/trace').exists() else root/'fresh'
        if base.name=='fresh':
            prepare(base)
            for lane in LANES:solve(base,*map(int,lane[1:].split('x')))
        build(root/'flow')
        lib=library(root)
        for lane in LANES+['N160x4']:
            extend(root/'flow',base,lane)
            sample_lane(root,base,lane,lib)
            if lane.endswith('x1'):sample_lane(root,base,lane,lib,True)
            if lane.startswith('N96'):
                dense.run(root,base,lib,lane)
                dense.pack(root/'dense'/lane)
        export(root,base)

if __name__=='__main__':
    run(*[Path(p).resolve() for p in sys.argv[1:3]])
