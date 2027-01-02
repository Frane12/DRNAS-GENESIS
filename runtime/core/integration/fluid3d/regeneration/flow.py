"""Continue the exact CORE 0.45 second-hit state and its original mobile labels."""
from pathlib import Path
import json, os, sys, subprocess, hashlib, gzip, struct
HERE = Path(__file__).resolve().parent
sys.path.insert(1,str(HERE.parent/'concentration'))
from evolve import prepare,solve,REPO,SA,NU,sha
from archive import compact,original
NS=SA.parents[1]/'ns_research'
REF=NS/'replays/0.45.0'
LANES=['N96x1','N96x2','N64x1','N64x2','N160x1','N160x2']

def parent(lane):
    # The quarter-step check is a continuation of the finer second hit.
    return 'N160x2' if lane=='N160x4' else lane

def reference(lane):
    lane=parent(lane)
    payload=(REF/(lane+'.json.gz')).read_bytes()
    if sha(payload)!=json.loads((REF/'registry.json').read_bytes())['lanes'][lane]['sha256']:
        raise ValueError('archived ledger')
    return json.loads(gzip.decompress(payload))['rows']

def build(root):
    root.mkdir(exist_ok=True,parents=True)
    prepare(root)
    src=(root/'native.cpp').read_text()
    # Accumulate RK-weighted viscous loss on every accepted update, including
    # a shortened first-hit step. Trial bisections never advance particles.
    src=src.replace('auto advance=', '''double loss=0;
 auto energy=[&](const Vec& a){double E=0;
 #pragma omp parallel for reduction(+:E)
 for(size_t i=0;i<g.F;i++)E+=(g.kz[i]==0?.5:1.)*(std::norm(a[i])+std::norm(a[g.F+i])+std::norm(a[2*g.F+i]));
 return E;};
 auto advance=''')
    src=src.replace('g.rhs(a,r,xp,dx);','g.rhs(a,r,xp,dx); if(track) loss=zval(g,a);')
    token='g.rhs(tmp,r,track?xt:empty,dx);'
    parts=src.split(token)
    if len(parts)!=4:raise ValueError('solver stages')
    src=parts[0]+''.join(token+f' if(track) loss+={b}*zval(g,tmp);'+a
                        for b,a in zip((2,2,1),parts[1:]))
    src=src.replace('event<2','event<(N>=128?3:4)').replace('a.swap(trial);','''
  double prev=energy(a),after=energy(trial),cost=h*nu*loss/3;
  printf("STEP %.17g %.17g %.17g %.17g %.17g\\n",t,h,prev,after,cost);
  if(!(after<prev && cost>0)){printf("REJECT\\n");return 3;}
  a.swap(trial);''')
    (root/'follow.cpp').write_text(src)
    subprocess.run(['g++','-std=c++17','-O3','-march=native','-fopenmp','-fno-math-errno',
                    'follow.cpp','-l:libfftw3_threads.so.3','-l:libfftw3.so.3','-o','follow'],cwd=root,check=True)

def name(t):
    return f'state_t{round(1.e5*t):06}.bin'

def validated(base,lane,t,path,expected):
    if base.name!='fresh':
        if sha(path.read_bytes())!=expected:raise ValueError('detached snapshot')
        return
    # Fresh FFTW replay can differ in low bits. Require matched milestones,
    # use its own actual field hashes and never mix in published samples.
    r=next(r for r in reference(lane)['clock'] if r['field_sha']==expected)
    row=next(s.split() for s in (base/parent(lane)/'trace').read_text().splitlines()
             if s.startswith('DYAD ') and name(float(s.split()[1]))==name(t))
    if (abs(float(row[1])-t)>1e-7 or abs(float(row[3])-r['E'])>1e-8 or
            abs(float(row[4])-r['Z'])>1e-5 or int(row[2])!=r['event']):
        raise ValueError('divergent prefix')

def extend(root,base,lane):
    n,k=map(int,lane[1:].split('x'))
    path=root/lane
    path.mkdir(exist_ok=True)
    log=path/'trace'
    frozen=reference(lane)['clock'][-1]
    src=base/parent(lane)/name(frozen['t'])
    validated(base,lane,frozen['t'],src,frozen['field_sha'])
    if frozen['event']!=2:
        raise ValueError('second hit must match the published field and all labels')
    if not log.exists() or 'COMPLETE' not in log.read_text():
        with log.open('w') as stream:
            subprocess.run(['./follow',str(n),str(.005/k),'.9',str(NU),'1' if k==4 else '3',
                            str(path/'state'),str(src),'2'],cwd=root,stdout=stream,
                           stderr=subprocess.STDOUT,check=True)
    for line in log.read_text().splitlines():
        if line.startswith('DYAD '):
            p=path/name(float(line.split()[1]))
            if p.exists():
                raw=p.read_bytes()
                packed=compact(raw)
                if original(packed)!=raw:raise ValueError('nonzero omitted modes')
                p.with_suffix('.modes').write_bytes(packed)
                p.unlink()
            if not p.with_suffix('.modes').exists():raise ValueError('missing continuation')
    print(lane,log.read_text().splitlines()[-1],flush=True)

if __name__=='__main__':
    dest,base=map(lambda x:Path(x).resolve(),sys.argv[1:3])
    build(dest)
    for lane in LANES:extend(dest,base,lane)
