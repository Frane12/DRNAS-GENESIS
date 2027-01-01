#!/usr/bin/env python3
"""DRNAS NS • unified research CLI"""
import argparse
from datetime import datetime, timezone
from fractions import Fraction as Q
import os
import platform
import sys
import subprocess
from pathlib import Path
if not __debug__ or os.environ.get('PYTHONOPTIMIZE'):
    raise SystemExit('Potrebne su uključene provjere. Isključite Python -O i PYTHONOPTIMIZE.')
for name in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:
    os.environ[name]='1'
from common import JOINT, ROOT, V, sha, save, read, require, nhc
import bridge
import check_arc
import plan
import numpy
import scipy
import sympy

def sources():
    files=list(ROOT.glob('*.py'))+list((ROOT/'tests').glob('*.py'))+[p for p in V.rglob('*') if p.is_file()
                      and '__pycache__' not in p.parts and 'bin' not in p.parts]
    return {**{p.relative_to(ROOT).as_posix():sha(p) for p in sorted(files)},
            **{'runtime/core/integration/fluid3d/'+p.name:sha(p) for p in sorted(JOINT.glob('*.py'))}}

def build(force=False):
    core=V/'core'
    bins=[core/'bin'/name for name in ('drnas-core','check-rup','factor-test')]
    if force or not all(p.is_file() and os.access(p,os.X_OK) for p in bins):
        print('Gradim DRNAS CORE u načinu CNF_ONLY.',flush=True)
        subprocess.run(['bash','build.sh'],cwd=core,env=dict(os.environ,CNF_ONLY='1'),
                       check=True,timeout=420)
    return {p.name:sha(p) for p in bins}

def inventory(p):
    return {x.relative_to(p).as_posix():sha(x) for x in sorted(p.rglob('*'))
            if x.is_file() and x!=p/'manifest.json'}

def arc_check(path,spec):
    cert=read(path)
    require(cert['spec']==spec,'arc specification')
    status=check_arc.verify(cert)
    return dict(file=path.name,spec=spec,bounds=cert['bounds'],status=status)

def wrap(folder,data,arcs,binaries):
    import report
    data['arcs']=arcs
    save(folder/'results.json',data)
    report.render(folder,data)
    save(folder/'manifest.json',dict(schema=1,python=platform.python_version(),
         numpy=numpy.__version__,scipy=scipy.__version__,sympy=sympy.__version__,
         source=sources(),binary=binaries,files=inventory(folder)))

def run(folder,cfg):
    plan.valid(cfg)
    bins=build()
    folder.mkdir(parents=True,exist_ok=False)
    save(folder/'config.json',cfg)
    data=plan.stages(cfg,folder)
    arcs=[]
    for i,s in enumerate(cfg['bridge']):
        p=folder/f'arc{i}.json'
        save(p,bridge.certificate(s))
        arcs.append(arc_check(p,s))
        print(s,arcs[-1]['status'],flush=True)
    wrap(folder,data,arcs,bins)
    print('Opća regularnost ostaje otvorena. Izvještaj',folder/'izvjestaj.html')

def verify(folder):
    m=read(folder/'manifest.json')
    require(m['schema']==1 and m['source']==sources(),'changed source')
    require(m['files']==inventory(folder),'changed or incomplete run')
    build()
    cfg=read(folder/'config.json')
    data=plan.stages(cfg,folder,replay=True)
    data['arcs']=[arc_check(folder/f'arc{i}.json',s) for i,s in enumerate(cfg['bridge'])]
    require(nhc.digest(data)==nhc.digest(read(folder/'results.json')),'results disagreement')
    print('PASS • podaci i certifikati odgovaraju. Opća regularnost ostaje otvorena.')

def search(folder,cfg,steps):
    """Reuse the first certified shape and bracket a sufficient test, not the PDE."""
    plan.valid(cfg)
    s=cfg['bridge'][0].copy()
    a=Q(s['amp'])
    low,high=Q(0),2*a
    folder.mkdir(parents=True,exist_ok=False)
    progress=[]
    for i in range(steps):
        mid=(low+high)/2
        spec=dict(s,amp=str(mid))
        c,r=bridge.arc(Q(s['d']),mid,Q(s['nu']),s['order'])
        for j,factor in enumerate([Q(1),Q(1),Q(3,2),Q(2),Q(5,2)]):
            trial=spec if j==0 else dict(spec,h=str(Q(s['h'])*factor),weighted=True)
            path=folder/f'arc{i}_{j}.json'
            save(path,bridge.assemble(trial,c,r))
            rec=arc_check(path,trial)
            progress.append(rec)
            if rec['status']!='UNKNOWN':
                break
        if rec['status']=='UNKNOWN':
            high=mid
        else:
            low=mid
        save(folder/'trials.json',dict(scope='POINTS_ONLY',trials=progress))
        print(str(mid),rec['status'],flush=True)
    print('Provjerene su samo pojedine amplitude. Datoteke u',folder)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    cmd=parser.add_subparsers(dest='task',required=True)
    cmd.add_parser('build')
    cmd.add_parser('test')
    for name in ('discovery','audit-discovery'):
        cmd.add_parser(name).add_argument('folder',type=Path)
    ver=cmd.add_parser('verify')
    ver.add_argument('folder',type=Path)
    for name in ['run','search']:
        p=cmd.add_parser(name)
        p.add_argument('--config',type=Path,default=ROOT/'configs/research.json')
        p.add_argument('--out',type=Path)
        if name=='search': p.add_argument('--steps',type=int,choices=range(1,17),default=4)
    a=parser.parse_args()
    if a.task=='build':
        build(True)
    elif a.task=='test':
        build()
        for argv in [['vendor/core/tests.py'],['-m','unittest','discover','-s','tests','-v']]:
            subprocess.run([sys.executable,*argv],cwd=ROOT,check=True)
    elif a.task=='discovery':
        import discovery_panel
        folder=a.folder.resolve()
        before=sources()
        discovery_panel.generate(folder)
        require(sources()==before,'changed source')
        save(folder/'manifest.json',dict(schema='DRNAS_NS_DISCOVERY_2',
             source=before,files=inventory(folder),python=platform.python_version(),
             numpy=numpy.__version__,scipy=scipy.__version__))
    elif a.task=='audit-discovery':
        import audit_discovery
        folder=a.folder.resolve()
        m=read(folder/'manifest.json')
        require(m['schema']=='DRNAS_NS_DISCOVERY_2' and m['source']==sources()
                and m['files']==inventory(folder),'changed discovery inputs')
        audit=audit_discovery.audit(folder)
        require(m['files']==inventory(folder),'changed discovery evidence')
        save(folder.parent/(folder.name+'-audit.json'),audit)
        print('PASS • T³ • globalna regularnost OPEN')
    elif a.task=='verify':
        verify(a.folder.resolve())
    else:
        folder=(a.out or Path('runs')/(a.task+'-'+datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ'))).resolve()
        cfg=read(a.config)
        if a.task=='run': run(folder,cfg)
        else: search(folder,cfg,a.steps)

if __name__=='__main__':
    main()
