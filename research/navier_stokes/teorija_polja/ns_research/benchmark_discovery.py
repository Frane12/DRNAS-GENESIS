"""Re-integrate the Cartesian 0.41.26 oblique benchmark from its initial Fourier modes."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import os
from pathlib import Path
import sys
import zipfile

for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'engine'))
import numpy as np
from common import require, read, save, sha
from fluid3d import discovery, nhc
from fluid3d.core import Field
from fluid3d.trajectory import drift
from audit_discovery import advective
from discovery_panel import decision
import physics_first as physics

ARCHIVE = (HERE.parent/'sustavi_4_0/systems_adversarial/core_physics_first_upgrade/panel_compact.zip')
PIN = '5ec4eea1a9d71656af570a94b952c60eca5603c2940f01ebb52c0df08a5a970d'


def replay(name,axis,folder):
    with zipfile.ZipFile(ARCHIVE) as archive:
        data = json.loads(archive.read(f'panel_compact/our/{name}_{axis}.json'))
    n = data['n']
    stride = 1 if axis=='base' else 2
    nu = data['nu']
    dt = data['T']/data['steps']
    require(n==(32 if axis=='space' else 24) and data['steps']==56*stride and
            data['T']==1.4 and nu==(.005 if name=='visc' else .00001) and
            data['eps']==(.002 if name=='base' else .15),'archive setup')
    mesh = k,q,mask = physics.grid(n)
    a = np.zeros_like(k,dtype=complex)
    for i,j,l,*z in data['initial_modes']:
        a[:,i,j,l] = np.array(z[:3])+1j*np.array(z[3:])
    field = Field(n)
    x = None
    worst,tail = 0.,0.
    aligned,samples = [],[]
    # These are fresh advective RK4 steps. Reference rows only enter the checks.
    def stage(u,p):
        return advective(u,mesh,nu,stage=True),drift(u,k,p,np.eye(3))[0]
    for i,ref in enumerate(data['rows']):
        first,dd,tensor,b = advective(a,mesh,nu)
        mass = q*np.sum(abs(a)**2,axis=0)
        Z = float(mass.sum()/2)
        D = float(nu*np.sum(q*mass))
        P = first+D
        R0 = dd/(2*Z)**2
        expected = [ref['Z'],ref['P'],ref['D'],discovery.baseline(ref)]
        error = float(np.max(abs(np.subtract([Z,P,D,R0],expected))))
        worst = max(worst,error)
        edge = mask & (abs(k).max(axis=0)>=.8*abs(k[:,mask]).max())
        fraction = float(mass[edge].sum()/(2*Z))
        tail = max(tail,fraction)
        require(error<1e-10 and ref['t']==i*dt and abs(fraction-ref['tail_Z'])<1e-12,
                'Cartesian trajectory or reference clock mismatch')
        samples.append(dict(t=i*dt,Z=Z,P=P,D=D,R0=R0,tail=fraction,transport=tensor))
        if i%stride==0:
            joint = field.observe(a,k,nu,x)
            if x is None:
                x = np.array(joint['material']['x'])
            nhc.equal(joint['acceleration']['Zddot'],dd,'Cartesian acceleration',1e-10)
            nhc.equal(joint['acceleration']['transport'],tensor,'Cartesian transport',1e-10)
            aligned.append(dict(t=i*dt,Z=Z,P=P,D=D,R0=R0,joint=joint))
            samples[-1].update(features=discovery.features(joint),channels=joint['acceleration'])
        if i<data['steps']:
            v = drift(a,k,x,np.eye(3))[0]
            c,w = stage(a+.5*dt*b,x+.5*dt*v)
            d,y = stage(a+.5*dt*c,x+.5*dt*w)
            e,z = stage(a+dt*d,x+dt*y)
            a = physics.project(a+dt*(b+2*c+2*d+e)/6,*mesh)
            x = (x+dt*(v+2*w+2*y+z)/6)%(2*np.pi)
    require(len(aligned)==57,'incomplete Cartesian trajectory')
    save(folder/f'{name}_{axis}.json',samples)
    print(name,axis,'max error',worst,'tail',tail,flush=True)
    return aligned,tail,worst,data['initial_modes']


def run(campaign,folder):
    require(sha(ARCHIVE)==PIN,'changed benchmark archive')
    model = read(campaign/'frozen.json')
    require(model==discovery.train(read(campaign/'train/base.json')['rows']),'training prefix mismatch')
    folder.mkdir(parents=True)
    output = dict(source=PIN,model=sha(campaign/'frozen.json'),scope='T3_CARTESIAN_TRANSFER_ONLY',
                  proof=False,regularity_all_data='OPEN',tests={})
    with ProcessPoolExecutor(max_workers=3) as pool:
        for name in ('base','strong','visc'):
            jobs = {k:pool.submit(replay,name,k,folder) for k in ('base','time','space')}
            data = {k:j.result() for k,j in jobs.items()}
            rows = {k:v[0] for k,v in data.items()}
            if name=='strong':
                original = data['base'][3]
            for k,(seq,tail,worst,modes) in data.items():
                require(physics.initial_match(data['base'][3],modes) and
                        [r['t'] for r in seq]==[r['t'] for r in rows['base']],'unpaired transfer')
                if name=='visc':
                    require(physics.initial_match(original,modes),'changed viscosity input')
            flags = {k:['SPECTRAL_TAIL_CAUTION'] if v[1]>.01 else [] for k,v in data.items()}
            margin = discovery.uncertainty([discovery.response(seq) for seq in rows.values()])
            checks = {k:discovery.evaluate(model,seq,margin) for k,seq in rows.items()}
            output['tests'][name] = dict(gate=decision(checks,flags),checks=checks,warnings=flags,
                errors={k:v[2] for k,v in data.items()},max_tail={k:v[1] for k,v in data.items()},
                sign_targets=discovery.sign_targets(rows),next_signs=discovery.next_signs(model,rows))
    output['raw'] = {p.name:sha(p) for p in sorted(folder.glob('*.json'))}
    save(folder/'results.json',output)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('campaign',type=Path)
    parser.add_argument('folder',type=Path)
    args = parser.parse_args()
    run(args.campaign,args.folder)
