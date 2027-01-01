"""Audit raw numerical evidence. No T³ result can issue an R³ receipt."""
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
import numpy as np
from scipy import fft
from common import require, read
import exact
import discovery_panel as panel
import repair_forecast
from panel_flow import state, scales
from fluid3d import discovery, nhc
from fluid3d.core import Field

AXES = (-3,-2,-1)


def rational():
    """Unrestricted finite convolutions, two independent evaluations at t=0."""
    rows = []
    coef = exact.coefficients(Q(1))
    v = exact.family(Q(1))
    def pressure(field):
        src = {}
        for p,a in field.items():
            for q,b in field.items():
                k = tuple(i+j for i,j in zip(p,q))
                if k!=exact.zero:
                    src[k] = src.get(k,0)+exact.dot(p,b)*exact.dot(q,a)/exact.dot(k,k)
        return {k:x for k,x in src.items() if x}
    ph = pressure(v)
    require(ph and ph==pressure({k:exact.scale(-1,a) for k,a in v.items()}),'initial pressure')
    for s,n,d1,d2 in [(1,8,5,7823),(1,10,0,7575),(1,12,-5,7383),(-1,10,-50,12575)]:
        nu = Q(n,100)
        c = dict(coef,P=s*coef['P'],B=s*coef['B'])
        data = exact.evaluate(c,nu)
        first,second = exact.independent(Q(1),nu,sign=s)
        require((first,second)==(data['Y'],data['Ydot'])==(Q(d1,100),Q(d2,10000)),
                'rational signed jet')
        rows.append(dict(sign=s,nu=str(nu),growth=str(first),acceleration=str(second)))
    return dict(status='PASS',scope='T3_INITIAL_JET_ONLY',pressure_modes=len(ph),rows=rows)


def physical(a):
    return fft.ifftn(a,axes=AXES,norm='forward').real


def advective(a,mesh,nu,stage=False):
    """Use (u·∇)u and DN applied to u_t. No differentiation of P or D."""
    k,q,mask = mesh
    grad = lambda b:physical(1j*b[:,None]*k)
    prod = lambda u,G:np.einsum('j...,ij...->i...',u,G)
    def momentum(b,adv):
        w = -fft.fftn(adv,axes=AXES,norm='forward')
        return mask*(w-k*np.sum(k*w,axis=0)/np.where(q,q,1)-nu*q*b)
    u,A = physical(a),grad(a)
    r = momentum(a,prod(u,A))
    if stage:
        return r
    dr = momentum(r,prod(physical(r),A)+prod(u,grad(r)))
    inner = lambda x,y:float(np.vdot(x,q*y).real)
    # Exact on the unpadded solver mesh since every cubic product has 3K<N.
    omega = np.stack([A[2,1]-A[1,2],A[0,2]-A[2,0],A[1,0]-A[0,1]])
    G = grad(fft.fftn(omega,axes=AXES,norm='forward'))
    tensor = [[np.mean(.5*(A[i,j]+A[j,i])*np.sum(G[:,i]*G[:,j],axis=0))
               for j in range(3)] for i in range(3)]
    return inner(a,r),inner(r,r)+inner(a,dr),tensor,r


def ablation():
    rows = []
    for family in ('jet','tg','mixed','random'):
        for nu in (.08,.12):
            mesh,_,lens,a = state(dict(family=family,nu=nu),(12,)*3)
            c = Field(12).observe(a,mesh[0],nu,None)['acceleration']
            _,dd,tensor,_ = advective(a,mesh,nu)
            direct = panel.physics.initial_response(a,*mesh,nu)*np.sum(mesh[1]*abs(a)**2)**2
            error = float(max(abs(c['Zddot']-dd),abs(c['Zddot']-direct)))
            nhc.equal(tensor,c['transport'],'all nine gradient contractions',1e-12)
            missing = 2*nu*float(np.sum(tensor))
            require(error<1e-11 and (family!='random' or abs(missing)>1e-4),'transport ablation')
            rows.append(dict(family=family,nu=nu,Zddot=dd,absolute_error=error,
                             transport=tensor,omission_error=abs(c['Zddot']-missing-dd),
                             projection=c['projection']))
    return rows


def raw(folder,spec,axis,steps):
    shape,stride = panel.lanes(spec)[axis]
    mesh,edge,lens,a = state(spec,shape)
    file = read(folder/(axis+'.json'))
    dt = panel.H/stride
    require(file['shape']==list(shape) and file['spec']==spec and file['dt']==dt,'raw metadata')
    rows = file['rows']
    with np.load(folder/(axis+'.npz'),allow_pickle=False) as data:
        modes = data['u']
    require(len(rows)==len(modes)==steps*stride+1,'raw trajectory length')
    worst = 0.
    nu = spec['nu']
    for i,(r,v) in enumerate(zip(rows,modes)):
        require(r['t']==i*dt,'sampling time')
        nhc.equal(abs(a[:,mesh[2]]-v),np.zeros_like(v.real),'independent trajectory',1e-12)
        a[:,mesh[2]] = v
        z,tail = scales(a,mesh,edge)
        first,dd,tensor,b = advective(a,mesh,nu)
        nhc.verify_frame(r['joint'],r)
        speed = np.max(np.sum(abs(physical(a))*(lens*np.array(shape))[:,None,None,None],axis=0))
        nhc.equal([r['cfl_adv'],r['cfl_visc'],r['D'],r['joint']['acceleration']['nu']],
                  [dt*speed/(2*np.pi),dt*nu*mesh[1][mesh[2]].max(),nu*np.sum(mesh[1]**2*abs(a)**2),nu],
                  'raw stability and viscosity',1e-12)
        nhc.equal(tensor,r['joint']['acceleration']['transport'],'transport tensor',1e-11)
        nhc.equal([z,tail,float(np.sum(abs(a)**2)/2),first,dd,dd/(2*z)**2],
                  [r['Z'],r['tail'],r['E'],r['P']-r['D'],r['joint']['acceleration']['Zddot'],r['R0']],
                  'raw spectral derivatives',1e-11)
        worst = max(worst,abs(dd-r['joint']['acceleration']['Zddot']))
        if i+1<len(rows):
            rhs = lambda v:advective(v,mesh,nu,stage=True)
            c = rhs(a+dt*b/2)
            d = rhs(a+dt*c/2)
            e = rhs(a+dt*d)
            a = a+dt*(b+2*c+2*d+e)/6
    return dict(nodes=len(rows),max_acceleration_error=worst)


def records(folder,spec):
    schedule,stop = repair_forecast.schedule(spec)
    paths = {k:folder/(k+'.json') for k in schedule}
    report = repair_forecast.summarize(paths)
    require(report==read(folder/'result.json'),'record verdict')
    for key,path in paths.items():
        data = read(path)
        rows = data['rows']
        shape,dt = schedule[key]
        require(data['shape']==list(shape) and data['spec']==spec and data['h']==dt
                and len(rows)==round(stop/dt)+1,'rollout metadata')
        nhc.equal(np.mean(data['weights']),rows[0]['material_volume'],'material labels')
        for i,r in enumerate(rows):
            require(r['t']==i*dt,'rollout clock')
            nhc.equal(r['selector_deficit']-r['deficit'],r['recruited_deficit']-r['lost_deficit'],
                      'membership effect',1e-12)
            nhc.equal(r['selector_volume']-rows[0]['selector_volume'],r['recruited']-r['lost'],
                      'selector volume',1e-12)
        for record in report['records']:
            if 't' not in record:
                continue
            j = round(record['t']/dt)
            totals = [sum(dt*(r['signed_rates'][i]+s['signed_rates'][i])/2
                      for r,s in zip(rows[:j],rows[1:j+1])) for i in range(5)]
            m = record['integrals'][key]
            nhc.equal([totals[0],sum(totals[1:3]),*totals[3:],m['same_matter_repair']+m['selection_effect']],
                      [m['geometry'],m['pressure'],m['viscous'],m['projection'],m['moving_repair']],
                      'integrated repairs',1e-12)
    return report


def audit(folder):
    cfg = read(panel.CONFIG)
    require(read(folder/'config.json')==cfg,'panel design')
    checks = {'train':raw(folder/'train',cfg['train'],'base',40)}
    source = read(folder/'train/base.json')['rows']
    frozen = discovery.train(source)
    require(not panel.warnings(source) and frozen==read(folder/'frozen.json'),'frozen model')
    tests = {}
    with ProcessPoolExecutor(max_workers=3) as pool:
        tasks = {name+'/'+axis:pool.submit(raw,folder/name,spec,axis,10)
                 for name,spec in cfg['tests'].items() for axis in panel.lanes(spec)}
        for key,task in tasks.items():
            checks[key] = task.result()
    for name,spec in cfg['tests'].items():
        tests[name] = panel.score(folder/name,spec,frozen)
        require(tests[name]==read(folder/name/'result.json'),'transfer verdict')
    rollouts = {k:records(folder/('rollout_'+k),cfg['tests'][k]) for k in cfg['rollouts']}
    result = panel.register(tests,rollouts,frozen)
    require(result==read(folder/'results.json'),'claim or scope changed')
    return dict(status='PASS',scope='T3_SPECTRAL_TRAJECTORIES_AND_MATERIAL_QUADRATURE',
                initial=rational(),transport_tests=ablation(),trajectories=checks,
                proof=False,regularity_all_data='OPEN')
