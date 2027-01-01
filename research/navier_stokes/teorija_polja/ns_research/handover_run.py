"""One persistent CORE lane. All experiments share the public runner's process deadline."""
import os
for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[name]='1'
os.environ['OMP_WAIT_POLICY']='PASSIVE'
import fcntl
import json
from pathlib import Path
import shutil
import sys
import platform
import subprocess
import handover_audit as audit
sys.path.insert(0,str(audit.C))
from evolve import run, write, sha, WORST, HERE, REPO, need
import balances, controls, feedback, genesis, memory, nemesis, observe, particles
from observe import np, read, save, literal
import scipy
from scipy.integrate import simpson

GRID=['K5-80','K5-112','K5-144','K5-80-half']
RESEARCH=Path(__file__).parent
VERSION='DRNAS_HANDOVER_1'
DESIGN={'K5-112':('opt09',112,20,.025,.008,.55),
        'K5-144':('opt09',144,20,.025,.008,1.1),
        'K8':('freeK8',64,6,.025,.005,.55),
        'K12':('freeK12',80,4,.02,.0025,.55),
        'K16':('freeK16',80,4,.01,.0025,.55)}
DETAIL={'K5-80':[0,2,7,10,13,14,20],'K5-112':[0,2,7,10,13,14,20],
        'K5-144':[10,20],'K5-80-half':[20,40],'K8':[0,5,6],'K12':[0,4],'K16':[0,4]}


def sources():
    files=list(HERE.glob('*.py'))+list(HERE.glob('*.cpp'))
    files.extend([HERE.parent/'simultaneous'/f for f in ('__init__.py','flow.py','genesis.py','rational.py')])
    files.extend([WORST/f for f in ('worst3d.py','compact_packet.py','worst_replays_final.json.gz')])
    files.extend([WORST/'ic'/f'{ic}.npz' for ic in ('opt09','freeK8','freeK12','freeK16')])
    files.append(WORST.parent/'JOJO_SIMULTANEOUS_3DNS_LEDGER.md')
    files.extend(RESEARCH/f for f in ('handover_run.py','handover_audit.py','HANDOVER_THEOREM.md',
                                      'SIMULTANEOUS_THEOREM.md'))
    return {str(p.relative_to(REPO)):sha(p) for p in sorted(files)}


def simulate(root,out):
    out.mkdir(exist_ok=True,parents=True)
    write(out/'bounds.json',genesis.certificate(RESEARCH))
    nemesis.report(root,out/'nemesis')
    for name in audit.CASES:
        work=root/name
        dst=out/name
        if name in DESIGN:
            ic,n,steps,sample,dt,cfl=DESIGN[name]
            run(work,WORST/'ic'/(ic+'.npz'),n,steps,sample,dt,cfl,threads=4)
        else:
            memory.run(work,80,half=name.endswith('half'))
        observe.nodes(work,dst/'nodes')
        if name=='K5-144':
            # Large full padded Hessians: release allocator arenas between nodes.
            # The low-memory path preserves the original mesh and every output.
            for i in DETAIL[name]:
                subprocess.run([sys.executable,str(HERE/'balances_lowmem.py'),str(work),
                                str(dst/'detail'),json.dumps([i])],check=True)
        else:
            balances.inspect(work,dst/'detail',DETAIL[name])
        if name in GRID:
            particles.series(work,dst/'particles')
        if name in ('K5-80','K5-80-half'):
            feedback.series(work,dst/'feedback')
        if name=='K5-80':
            balances.inspect(work,dst/'extra',[10,20],12)
    reconstructed=root/'K5-112-record'
    memory.run(reconstructed,112)
    feedback.series(reconstructed,out/'K5-112'/'feedback')
    balances.inspect(reconstructed,out/'K5-112'/'return',[10,20])
    controls.supplements(root,out)


def signs(panel):
    a=np.asarray(panel)
    low=a.min(0)
    high=a.max(0)
    spread=high-low
    return np.where(low>spread,1,np.where(high<-spread,-1,0))


def replay_stages(root,out):
    # The larger cap in this diagnostic replay never binds. Check the original
    # state, particles and RK ledger before using the extra passive channels.
    first=root/'K5-112'
    second=root/'K5-112-record'
    a,b=[json.loads((f/'run.json').read_text()) for f in (first,second)]
    need(len(a['rows'])==len(b['rows'])==21,'incomplete reconstruction')
    defects=[]
    for v,w in zip(a['rows'],b['rows']):
        need(v['t']==w['t'] and v['steps']==w['steps'] and sha(second/w['path'])==w['sha256'],
             'changed output clock')
        with np.load(first/v['path']) as old,np.load(second/w['path']) as new:
            defects.append([audit.peak(new['u'][:4]-old['u']),audit.peak(new['x']-old['x']),
                            audit.peak(new['ledger']-old['ledger'])])
    need(np.max(defects)<1e-8,'different reconstructed path')
    save(out/'K5-112'/'reconstruction.json.gz',dict(comparison=defects,diagnostic=b))


def cohorts(folder):
    # The entire initial supports of C and N fit in the sampled cube.
    x=np.load(folder/'000.npz')['x']
    f0=np.prod(np.cos((x[1:]-x[0])/2)**8,axis=1)
    mu=observe.zones(f0)[0][1]
    result={}
    for i,j in [(10,14),(10,20),(14,20)]:
        def pull(idx):
            with np.load(folder/f'{idx:03}.npz') as f:
                return f['P'][1:]
        a,b=pull(i),pull(j)
        pair=2*(a>0).astype(int)+(b>0)
        factor=(2.4/(2*np.pi))**3
        def cells(mask):
            value=(b-a)*mu*factor
            return np.bincount(pair[mask],weights=value[mask],minlength=4).reshape(2,2)/value[mask].size
        result[f'{i}-{j}']=dict(estimate=cells(slice(None)),blocks=[
            cells(slice(k,k+1024)) for k in range(0,4096,1024)])
    return result


def mechanism(out):
    data={name:audit.rows(out/name/'nodes') for name in GRID}
    same={k:(d[::2] if len(d)>21 else d) for k,d in data.items()}
    for k,d in same.items():
        need(len(d)==21 and max(abs(r['solve']['t']-i*.025) for i,r in enumerate(d))<1e-12,'inconsistent clocks')
    counts={}
    for i,j in [(10,14),(14,20)]:
        def pull(key,idx):
            return np.stack([np.load(out/k/'particles'/f'{idx:03}.npz')[key] for k in GRID])
        x=pull('x',0)
        mu=observe.zones(np.prod(np.cos((x[:,1:]-x[:,0:1])/2)**8,axis=2))[0][1]
        brake=pull('brake',i)[:,1:]
        tilt=pull('tilt',i)[:,1:]
        p=pull('P',i)[:,1:]
        d=pull('P',j)[:,1:]-p
        hit=(mu.min(0)>.5)&(signs(brake)<0)&(signs(tilt)>0)
        counts[str(i)]=dict(both=hit.sum(),gain=(hit&(signs(d)>0)).sum(),
                            decline=(hit&(signs(d)<0)).sum(),
                            reversal=(hit&(signs(p)<0)&(signs(p+d)>0)&(signs(d)>0)).sum())
    band=np.array([[d['zone']['P'] for d in v] for v in same.values()])
    cloud=np.array([[d['zone']['cloud']['P'] for d in v] for v in same.values()])
    tail=np.array([[d['solve']['tail'] for d in v] for v in same.values()])
    # The cloud covers only the initial local cube. Do not equate its outside
    # portion with the entire complement in the Eulerian quadrature.
    local=signs(np.concatenate((band[:,:,:2],cloud[:,:,:2]),axis=0))
    sign=signs(band)
    spectra=np.linalg.eigvalsh([[d['zone']['rate'][2] for d in v] for v in same.values()])
    lag=particles.lag(out,GRID)
    save(out/'lag.json.gz',lag)
    old={k:feedback.audit(audit.rows(out/k/'feedback')) for k in ('K5-80','K5-80-half','K5-112')}
    bounds=[audit.metrics(d) for d in data.values()]
    spread=signs([d['zonal'] for d in bounds])
    first=int(next((i for i in range(2,21) if signs(spectra)[i,0]>0),-1))
    adverse=any(r['decline']>0 for r in counts.values())
    brake=all(d[2]['marker']['P']<0<d[2]['eigen'][0] for d in same.values())
    success=bool(np.all(local[2]==[-1,1]) and local[7,1]<0 and sign[7,2]>0 and local[14,1]>0)
    quadrature=[]
    for d in audit.rows(out/'K5-80'/'extra'):
        coarse=read(out/'K5-80/detail'/('%03d.json.gz'%round(d['solve']['t']/.025)))
        quadrature.append(dict(t=d['solve']['t'],points=d['shape'][0],closure=audit.check_full(d),
              max_P_error=audit.peak(np.array(d['P'])-coarse['P']),
              pressure_change=audit.peak(np.array(d['terms']['pressure'])-coarse['terms']['pressure'])))
    extra={k:cohorts(out/k/'particles') for k in GRID}
    return dict(cohorts=extra,phase_order='PASS' if success else 'REFINE',integral_signs=spread,common_signs=sign,
                local_signs=local,rest_min_eig=spectra[:,:,0],rest_first_spd_sample=first,
                sample_tails=tail,lag=counts,feedback=old,quadrature=quadrature,
                hypotheses=dict(marker_blocks_global_spd='REFUTED' if brake else 'OPEN',
                    brake_and_tilt_force_next_P_gain='REFUTED' if adverse else 'OPEN',
                    isotropic_reconstruction='REFUTED' if all(abs(b['directed']-b['isotropic'])>.5
                                                             for b in bounds) else 'OPEN',
                    return_magnitude='REFINE',second_doubling='REFINE',
                    universal_lower_price='OPEN',infinite_regeneration='OPEN'),
                next='Spatial refinement of the signed C to N to C record and particle lag.',
                proof=False,regularity='OPEN')


def seal(root,out):
    for name in audit.CASES:
        dst=out/name
        shutil.copyfile(root/name/'run.json',dst/'run.json')
        book=json.loads((dst/'run.json').read_text())
        for row in book['rows']:
            need(sha(root/name/row['path'])==row['sha256'],'raw sample')
    replay_stages(root,out)
    for name in ('K5-112','K5-80'):
        for i in (10,20):
            dst=out/name/'checkpoints'
            dst.mkdir(exist_ok=True)
            shutil.copyfile(root/name/f'{i:03}.npz',dst/f'{i:03}.npz')
    for ic in (root/'challengers').glob('*.npz'):
        shutil.copyfile(ic,out/'nemesis'/ic.name)
    design=mechanism(out)
    write(out/'registry.json',json.loads(json.dumps(design,default=literal,allow_nan=False)))
    exclude=['manifest.json','audit.json','report.html','transfers.csv']
    files={str(f.relative_to(out)):sha(f) for f in sorted(out.rglob('*')) if f.is_file() and f.name not in exclude}
    write(out/'manifest.json',dict(schema=VERSION,base=audit.BASE,files=files,sources=sources(),
          python=platform.python_version(),scipy=scipy.__version__,numpy=np.__version__,proof=False,regularity='OPEN'))


def campaign(root,dst):
    root.mkdir(exist_ok=True,parents=True)
    out=root/'results'
    with (root/'.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        done=(out/'manifest.json').exists()
        if not done:
            if any(root.glob('*/run.json')):
                (root/'resumed').touch()
            simulate(root,out)
            seal(root,out)
        review=audit.verify(out)
        results=json.loads((out/'registry.json').read_text())
        write(dst,dict(schema=VERSION,results=str(out),status=review['reference'],
              mechanism=results['phase_order'],proof=False,regularity='OPEN',numerical='REFINE',
              cached=done,manifest=sha(out/'manifest.json'),next=results['next']))


if __name__=='__main__':
    campaign(Path(sys.argv[1]),Path(sys.argv[2]))
