"""One bounded workflow, continued from the last completed time sample."""
import os
for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[var]='1'
os.environ['OMP_WAIT_POLICY']='PASSIVE'
import fcntl
import gzip
from evolve import prepare,solve,REPO,IC,DY,SA
from refine import track,high,measure,critical
from records import *
import energy,shape,sys,nemesis,counter,synchrony,pressure,renewal,stages
from measure import frames

NS=SA.parents[1]/'ns_research'
MESH=(96,64,128,144,160)
FILES=['renewal','pressure','signed','clock','shape','full','sixth','jerk','pad160','shape125','shape160']
LANES=[f'N{N}x{step}' for N in MESH for step in (1,2)]

def source_hashes():
    files=list(HERE.glob('*.py'))+[HERE/'moments.cpp',HERE/'stages.cpp',IC,DY/'nemesis_refine/dyad_native.cpp',
            DY/'SHA256_DYADIC',NS/'concentration_certificate.py']
    return {str(f.relative_to(REPO)):sha(f.read_bytes()) for f in files}

def combine(root,lane):
    group={k:read(root/k/lane) for k in FILES}
    clock=group['clock']
    if not clock or len(clock)!=len(group['shape']) or len(clock)!=len(group['signed']):
        raise ValueError('incomplete timeline')
    jets={j['field_sha']:j for j in group['full']}
    for r,a in zip(clock,group['shape']):
        if a['field_sha']!=r['field_sha']:
            raise ValueError('detached amplitude')
        r['chi_a']=a['chi_a']
        r['Fa']=r['chi_a']*max(0.,r['eta'])**2
    for r,s in zip(clock,group['signed']):
        if s['field_sha']!=r['field_sha']:
            raise ValueError('wrong signed marker')
        r['W']=s['W']
        r['phi_over_Bdd']=s['phi_over_Bdd']
        r['logZ_rate']=s['logZ_rate']
    table=summary(clock)
    precise=summary(group['full']) if len(jets)==len(clock) else None
    for block,rows in zip(table,blocks(clock)):
        for name,rule in [('simpson',simpson),('trapezoid',trapezoid)]:
            v=block[name]
            t=np.array([r['t'] for r in rows])
            v['Fa_mass']=rule([r['Fa']*r['C']*r['M'] for r in rows],x=t)
            v['Fa_ratio']=v['Fa_mass']/v['mass']
            v['chi_a']=rule([r['chi_a']*r['C']*r['M'] for r in rows],x=t)/v['mass']
            v['logZ_error']=rule([r['logZ_rate'] for r in rows],x=t)-np.log(2)
            v['square']=rule([r['W']*r['C']*r['M'] for r in rows],x=t)
            v['gross']=rule([r['phi_over_Bdd']*r['C']*r['M']/54 for r in rows],x=t)
            v['action_endpoint']=(rows[0]['E']-rows[-1]['E'])*rows[0]['F']*rows[0]['C']
            v['action_increment']=v['weighted']-v['action_endpoint']
            if precise:
                # Integration by parts with no assumption about the future energy.
                seq=[jets[r['field_sha']] for r in rows]
                fitted={r['field_sha']:r for r in group['renewal']}
                v['renewal']=renewal.envelope(seq,fitted,rule)
                rhs=[]
                for r in seq:
                    j=r['rates']['projected']
                    rhs.append((r['E']-seq[-1]['E'])*(j['C']*r['F']+j['F']*r['C']))
                exact=seq[0]['F']*seq[0]['C']*(seq[0]['E']-seq[-1]['E'])
                v['action_check']=exact+rule(rhs,x=t)
                v['positive_envelope']=exact+trapezoid(np.maximum(rhs,0.),x=t)
    return dict(lane=lane,rows=group,table=table,precise=precise)

def needs_quarter(a,b):
    # Predefined endpoint gate, distinct from the spatial projection warning.
    for p,q in zip([d for d in a if d['event']],[d for d in b if d['event']]):
        if any(abs(p[k]-q[k])>1.e-4*(1+abs(q[k])) for k in ('t','C','F','chi','eta')):
            return True
        x,y=[r['rates']['projected']['logC'] for r in (p,q)]
        if x*y<=0 or abs(x-y)>1.e-3*(1+abs(y)):
            return True
    return False

def export(root):
    dest=root/'ledger'
    dest.mkdir(exist_ok=True)
    stats={}
    names=list(LANES)
    controls={}
    for N in MESH:
        q=needs_quarter(*[read(root/'full'/f'N{N}x{step}') for step in (1,2)])
        controls[str(N)]=q
        if q:names.append(f'N{N}x4')
    for lane in names:
        d=combine(root,lane)
        raw=json.dumps(d,default=literal,separators=(',',':'),allow_nan=False).encode()
        z=gzip.compress(raw,compresslevel=6,mtime=0)
        (dest/(lane+'.json.gz')).write_bytes(z)
        end=d['rows']['full'][-1]
        stats[lane]=dict(nodes=len(d['rows']['clock']),jets=len(d['rows']['full']),
                   tail=end['tail'],full=end['full'],projected=end['rates']['projected']['logC'],
                   status='REFINE' if end['tail']>.01 or abs(end['full']-end['rates']['projected']['logC'])>.01 else 'OPEN',
                   sha256=sha(z))
    save(dest/'nemesis.json',json.loads((root/'nemesis.json').read_bytes()))
    save(dest/'counter.json',counter.check())
    save(dest/'stages.json',json.loads((root/'stages.json').read_bytes()))
    subprocess.run([sys.executable,'-B',str(NS/'concentration_certificate.py'),str(dest/'constant.json')],check=True)
    save(dest/'registry.json',dict(schema='CONCENTRATION_1',source=source_hashes(),lanes=stats,
         controls=controls,proof=False,regularity='OPEN',scope='periodic volume means',
         analytical='CONDITIONAL',numerical='REFINE' if any(r['status']=='REFINE' for r in stats.values()) else 'OPEN',
         next='bound the signed regeneration of FC on one diverging sequence of energy-clock blocks',
         hashes={k:sha((dest/k).read_bytes()) for k in ('nemesis.json','counter.json','constant.json','stages.json')}))

def run(root):
    root.mkdir(exist_ok=True,parents=True)
    with (root/'.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        receipt=root/'sources.json'
        sources=source_hashes()
        if receipt.exists() and json.loads(receipt.read_bytes())!=sources:
            raise ValueError('campaign sources changed')
        save(receipt,sources)
        prepare(root/'flow')
        for n in MESH:
            factors=[1,2]
            for step in factors:
                lane=f'N{n}x{step}'
                solve(root/'flow',n,step)
                track(root,lane)
                shape.add(root,lane)
                synchrony.add_signs(root,lane)
                if n<=96:measure(root,lane)
                else:high(root,lane)
                pressure.add(root,lane)
                if n<=96:renewal.add(root,lane)
                if step==2 and needs_quarter(*[read(root/'full'/f'N{n}x{i}') for i in (1,2)]):
                    factors.append(4)
        for size in (125,160):
            shape.add(root,'N96x1',size)
        energy.checks(root)
        stages.check(root)
        measure(root,'N96x1',lambda r:r[2]=='2',160)
        if not (root/'nemesis.json').exists():
            nemesis.challenge(root)
        export(root)

if __name__=='__main__':
    run(Path(sys.argv[1]).resolve())
