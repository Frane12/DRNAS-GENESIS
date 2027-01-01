"""One fixed family split and one pre-registered deployment decision on T³."""
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from common import ROOT, read, require, save, sha
from fluid3d import discovery as core, nhc
from fluid3d.core import Field
from fluid3d.trajectory import advance, geometry
from discovery_run import assess
from panel_flow import state, scales, physics
import repair_forecast
from shell_balance import TAIL_LIMIT, ADV_LIMIT, VISC_LIMIT

CONFIG = ROOT/'configs/discovery.json'
H = .02


def lanes(spec):
    base, fine = ((16,24,16),(22,36,22)) if spec['family']=='oblique' else ((16,)*3,(24,)*3)
    return dict(base=(base,1),time=(base,2),space=(fine,1))


def sample(a, mesh, edge, field, nu, x, J, t, dt):
    k,q,mask = mesh
    d = field.observe(a,k,nu,x)
    d['geometry'] = geometry(J,d['material'])
    z,tail = scales(a,mesh,edge)
    R0 = physics.initial_response(a,*mesh,nu)
    D = float(nu*np.sum(q*q*abs(a)**2))
    H0 = (d['P']-D)/(2*z**2)
    vmax = np.max(np.sum(abs(physics.inv(a))*(field.lens*np.array(q.shape))[:,None,None,None],axis=0))
    row = dict(t=t,Z=z,E=d['E'],P=d['P'],D=D,H=H0,Htau=2*R0/z-4*H0**2,R0=R0,
               cfl_adv=float(dt*vmax/(2*np.pi)),cfl_visc=float(dt*nu*q[mask].max()),
               tail=tail,joint=d)
    nhc.verify_frame(d,row)
    return row


def simulate(folder, spec, axis, steps):
    shape, stride = lanes(spec)[axis]
    mesh,edge,lens,a = state(spec,shape)
    field = Field(shape,lens)
    # Same physical material label even if the sampled maximum shifts across grids.
    x,J = np.array([.37,.81,1.42])/lens,np.eye(3)
    rows, velocities = [], []
    dt = H/stride
    for i in range(steps*stride+1):
        velocities.append(a[:,mesh[2]])
        rows.append(sample(a,mesh,edge,field,spec['nu'],x,J,i*dt,dt))
        if i < steps*stride:
            b = physics.step(a,*mesh,spec['nu'],dt)
            x,J = advance(a,b,mesh[0],x,J,dt,lens)
            a = b
    save(folder/(axis+'.json'),dict(shape=shape,spec=spec,dt=dt,rows=rows))
    np.savez_compressed(folder/(axis+'.npz'),u=velocities)
    return rows


def warnings(rows):
    return [label for key,label,limit in [('tail','SPECTRAL_TAIL',TAIL_LIMIT),
              ('cfl_adv','ADVECTIVE_CFL',ADV_LIMIT),('cfl_visc','VISCOUS_CFL',VISC_LIMIT)]
            if max(r[key] for r in rows)>limit]


def decision(checks, flags, model=None):
    """Require a gain larger than its measured variation across both refinements."""
    if any('TAIL' in f for flags0 in flags.values() for f in flags0):
        return dict(status='REFINE')
    if (set(checks)!={'base','time','space'} or set(flags)!=set(checks) or any(flags.values())
            or any(c['status']!='EVALUATED' for c in checks.values())):
        return dict(status='UNKNOWN')
    if model is None:
        gains = [c['gain_over_physics'] for c in checks.values()]
        model = 'forecast'
    else:
        gains = [c['rhs_relative_l2']-c['models'][model]['relative_l2'] for c in checks.values()]
    spread = float(core.uncertainty(gains))
    clean = all(c['models'][model]['status']=='WITHIN_TOLERANCE' for c in checks.values())
    status = 'UNKNOWN'
    if min(gains)>spread and clean:
        status = 'PASS'
    elif max(gains)<-spread or all(c['models'][model]['status']=='CONTRADICTED'
                                  for c in checks.values()):
        status = 'REFUTED'
    return dict(status=status,gains=gains,uncertainty=spread)


def score(folder, spec, frozen):
    aligned, reports = {}, {}
    for axis,(_,stride) in lanes(spec).items():
        rows = read(folder/(axis+'.json'))['rows']
        reports[axis] = dict(warning=warnings(rows),fluid3d=dict(warnings=[]))
        aligned[axis] = rows[::stride]
        require([r['t'] for r in aligned[axis]]==[i*H for i in range(11)],'misaligned transfer')
    data = assess(frozen,aligned,reports,{k:k for k in aligned})
    data['gate'] = decision(data['checks'],data['warnings'])
    data['diagnostics'] = {key:decision(data['checks'],data['warnings'],key)
                           for key in frozen['models']}
    data['spec'] = spec
    data['initial_energy'] = aligned['base'][0]['E']
    return data


def transfer(folder, spec, frozen):
    folder.mkdir()
    for axis in lanes(spec):
        print('TRANSFER',folder.name,axis,flush=True)
        simulate(folder,spec,axis,10)
    save(folder/'result.json',score(folder,spec,frozen))


def register(tests, rollouts, frozen):
    cfg = read(CONFIG)
    require(set(tests)==set(cfg['tests']) and set(rollouts)==set(cfg['rollouts']),'missing family')
    groups = {}
    opponents = []
    summary = {}
    for name,item in tests.items():
        spec = item['spec']
        group = spec['family']
        require(spec==cfg['tests'][name] and group!=cfg['train']['family'],'train/test leakage')
        gate = item['gate']
        groups.setdefault(group,[]).append(gate['status'])
        if gate['status']=='REFUTED':
            opponents.append((max(gate['gains']),name))
        summary[name] = dict(status=gate['status'],E0=item['initial_energy'],
             errors={k:{m:p['relative_l2'] for m,p in c.get('models',{}).items()}
                     for k,c in item['checks'].items()})
    def aggregate(states):
        if 'REFUTED' in states:
            return 'REFUTED'
        return 'PASS' if set(states)=={'PASS'} else 'UNKNOWN'
    families = {k:aggregate(v) for k,v in groups.items()}
    status = aggregate(families.values())
    # All alternatives were frozen together. Their diagnostics cannot override the choice.
    diagnostics = {key:aggregate([item['diagnostics'][key]['status'] for item in tests.values()])
                   for key in frozen.get('models',{})}
    return dict(schema=core.SCHEMA,scope=physics.POLICY['scope'],target=core.TARGET,
                learned_target=core.RESIDUAL,candidate=frozen['candidate'],tests=summary,
                families=families,family_gate=status,diagnostics=diagnostics,
                refine=[k for k,v in summary.items() if v['status']=='REFINE'],
                nemesis=min(opponents)[1] if opponents else None,
                deployed=frozen['candidate'] if status=='PASS' else 'physics',
                rollouts=rollouts,proof=False,verified_claims=[],regularity_all_data='OPEN',
                R3=dict(status='UNKNOWN',analytical_premises=False,all_frequencies=False,
                        rational_certificate=False))


def generate(folder):
    cfg = read(CONFIG)
    folder.mkdir(parents=True)
    save(folder/'config.json',cfg)
    train = folder/'train'
    train.mkdir()
    rows = simulate(train,cfg['train'],'base',40)
    require(not warnings(rows),'unclean training data')
    model = core.train(rows)
    require(model is not None,'no training prefix')
    save(folder/'frozen.json',model)
    stamp = sha(folder/'frozen.json')
    # No test field is constructed until the formula is on disk.
    with ProcessPoolExecutor(max_workers=3) as pool:
        jobs = [pool.submit(repair_forecast.run,folder/('rollout_'+k),cfg['tests'][k])
                for k in cfg['rollouts']]
        jobs.extend(pool.submit(transfer,folder/k,spec,model) for k,spec in cfg['tests'].items())
        for job in jobs:
            job.result()
    require(stamp==sha(folder/'frozen.json'),'formula changed during transfer')
    tests = {k:read(folder/k/'result.json') for k in cfg['tests']}
    long = {k:read(folder/('rollout_'+k)/'result.json') for k in cfg['rollouts']}
    save(folder/'results.json',register(tests,long,model))
