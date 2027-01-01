"""NHC numerical checks. Recompute the signed identities from primitive entries."""
import numpy as np
from scipy import fft
from . import CUTS
from .experiments import CAUTION,DT,ROLES
from .flow import Mesh,Stage,need,norm
from .jojo import TRACE,aligned


def rotation(s):
    """Permute physical axes and permute the grid, including its non-unit lengths."""
    p = [1,2,0]
    g = s.g
    other = Mesh(np.array(g.shape)[p],g.lens[p])
    permute = lambda u:u[p].transpose(0,2,3,1)
    t = Stage(other,other.hat(permute(s.u)),s.nu)
    return max(norm(t.rates-s.rates[...,p,:][...,p]),norm(t.masses-s.masses[...,p,:][...,p]),
               norm(other.real(t.R)-permute(g.real(s.R))),norm(t.hessian-s.hessian[p][:,p].transpose(0,1,3,4,2)))


def independent(s):
    """Complex FFT advection and linearized convection, independent of rotational rFFT."""
    v = s.u
    g = s.g
    axes = (-3,-2,-1)
    hat = lambda a:fft.fftn(a,axes=axes,norm='forward')
    inv = lambda a:fft.ifftn(a,axes=axes,norm='forward').real
    modes = np.array(np.meshgrid(*[np.rint(np.fft.fftfreq(n)*n) for n in g.shape],indexing='ij'))
    mask = (abs(modes)<=g.K[:,None,None,None]).all(0)
    k = modes*g.lens[:,None,None,None]
    q = np.sum(k*k,axis=0)
    a = hat(v)*mask
    def conv(u,b):
        return np.einsum('j...,ij...->i...',u,inv(1j*b[:,None]*k))
    def rhs(b,advection):
        x = -hat(advection)
        return (x-k*(k*x).sum(0)/np.where(q,q,1)-s.nu*q*b)*mask
    r = rhs(a,conv(v,a))
    rt = rhs(r,conv(inv(r),a)+conv(v,r))
    dd = np.sum(q*(abs(r)**2+(a.conj()*rt).real))
    return max(norm(inv(r)-g.real(s.R)),norm(inv(rt)-g.real(s.tangent)),abs(float(dd)-s.derivatives[1]))


def details(data,frame,i,nu):
    errors = dict(frame['checks'])
    need(set(errors)=={'pressure','trace','jerk','tangent','momentum','curl','rotation','advective'},
         'missing pressure, projection or independent control')
    need(set(frame['zone_vectors'])==set('u omega stretch u_t u_tt material_a material_jerk pressure_force viscous projection'.split()),
         'missing vector channel')
    need(set(frame['acceleration'])==set('geometry pressure projection lap_omega lap_strain gradient_transport quadratic'.split()),
         'missing enstrophy acceleration channel')
    need(np.shape(frame['T'])==(3,3) and np.shape(frame['labels']['dye_residual_rms'])==(8,)
         and frame['projection_rms']>=0.,'incomplete projection or transport')
    def test(name,x):
        errors[name] = norm(np.asarray(x))
    rates,storage = data['rates'][i],data['storage'][i]
    for j,key in enumerate(('E','Z')):
        pair = np.asarray(frame[key])
        need(pair.shape==(16,3,7,7,7),'incomplete ordered band pairs')
        test(key+'_pair_balance',pair[:,:,1]-pair[:,:,2:].sum(2))
        test(key+'_pair_symmetry',pair-pair.swapaxes(-1,-2))
        test(key+'_partition',pair[:8].sum(0)-pair[8:].sum(0))
        whole = pair[:8].sum(0)
        diag = np.diagonal(whole,axis1=-2,axis2=-1)
        test(key+'_cross',whole-np.eye(7)*diag[...,None])
        test(key+'_storage',diag[:,0].T-np.diagonal(storage[j],axis1=-2,axis2=-1))
        test(key+'_sources',diag[:,3:].transpose(1,2,0)-
             np.diagonal(rates[4*j:4*j+4],axis1=-2,axis2=-1))
        test(key+'_material',pair[8:,:,0].sum((1,2,3))-data['parcel_'+key][i])
    TE,TZ,SZ = np.asarray(frame['triads'])
    for name,v,k in [('TE',TE,0),('TZ',TZ,4),('SZ',SZ,5)]:
        need(v.shape==(3,7,7,7),'missing triad')
        if k!=5:
            test(name+'_antisymmetry',v+v.swapaxes(1,2))
        test(name+'_global',v.sum((2,3)).T-np.diagonal(rates[k],axis1=1,axis2=2))
    names = ('advection','heat','motion','deformation','stretch','pressure_iso','pressure_dev',
             'viscous_cross','projection')
    M = {k:np.asarray(v) for k,v in frame['M'].items()}
    need(set(M)==set(names)|{'storage','derivative'},'production channels')
    test('production_law',M['derivative']-sum(M[k] for k in names))
    test('production_partition',[x[:8].sum(0)-x[8:].sum(0) for x in M.values()])
    test('P',M['storage'][:8].sum()-TRACE(rates[5]).sum())
    for name,x in {**frame['zone_vectors'],**{k:frame[k] for k in ('A','S','H')}}.items():
        v = np.asarray(x)
        test('partition_'+name,v[:8].sum(0)-v[8:].sum(0))
    p = frame['points']
    A,H = np.moveaxis(p['A'],-1,0),np.moveaxis(p['H'],-1,0)
    test('pressure_local',TRACE(H)+TRACE(A@A))
    test('point_omega',np.asarray(p['omega'])[:,:8]-data['omega'][i])
    test('peak',np.sum(np.asarray(p['omega'])[:,-1]**2)-data['peak_w2'][i])
    test('particle_positions',np.asarray(p['x'])[:,:8]-data['particles'][i])
    test('J',np.linalg.det(np.moveaxis(p['J'],-1,0))-data['detJ'][i])
    test('partition_weights',frame['labels']['partition'])
    split = frame['acceleration']
    test('gradient_transport',split['gradient_transport']-2*nu*np.sum(frame['T']))
    test('Zddot',sum(split.values())-data['derivatives'][i,1])
    test('pressure_in_Zddot',split['pressure']-
         (M['pressure_iso'][:8]+M['pressure_dev'][:8]).sum())
    need('rotation' in errors and 'advective' in errors and np.isfinite(frame['Z3'])
         and np.isfinite(frame['jerk_rms']),'missing numerical control')
    return errors


def trajectory(d,g,nu,h):
    storage,rates,work = (d[k] for k in ('storage','rates','work'))
    E,Z = (TRACE(storage[:,j]).sum(1) for j in (0,1))
    count = len(E)
    need(storage.shape==(count,2,7,3,3) and rates.shape==work.shape==(count,8,7,3,3),
         'missing tensor channel')
    need(np.array_equal(d['t'],h*np.arange(count)) and np.all(Z>0),'clock or zero enstrophy')
    need(all(np.isfinite(v).all() for v in d.values()),'nonfinite ledger')
    residual = storage-storage[0]-work.reshape(count,2,4,7,3,3).sum(2)
    R = rates[:,[4,5,7]].sum(1)
    pos = np.linalg.eigvalsh(R).clip(min=0).sum(-1)
    c = g.c
    def weighted(x):
        return np.linalg.norm(np.divide(x,c,out=np.zeros_like(x),where=c!=0),axis=-1)
    need(not np.any(pos[:,c==0]),'input in an empty shell')
    instant = weighted(pos)/(2*np.sqrt(2*E)*Z)
    budget = 2*np.sqrt(2)/(3*nu)*(E[0]**1.5-E[-1]**1.5)
    integral = float(weighted(d['cost'][-1]))
    errors = dict(momentum=norm(TRACE(rates[:,0]).sum(1)),
            pressure=norm(TRACE(rates[:,1])),transport=norm(TRACE(rates[:,4]).sum(1)),
            energy=norm(TRACE(rates[:,2]).sum(1)+2*nu*Z),
            enstrophy=norm(TRACE(rates[:,4:].sum(1)).sum(1)-d['derivatives'][:,0]),
            symmetry=max(norm(x-x.swapaxes(-1,-2)) for x in (storage,rates,work)),
            volume_E=norm(d['parcel_E'].sum(1)-E),volume_Z=norm(d['parcel_Z'].sum(1)-Z),
            projection=float(d['max_projection'].max()),positive=norm(pos-d['positive']),
            PSD=max(0.,-float(np.linalg.eigvalsh(storage).min())),
            viscous=max(0.,float(np.linalg.eigvalsh(rates[:,[2,6]]).max())))
    flags = []
    for condition,label in [
        (max(errors.values())>1e-8,'SIGNED_IDENTITY'),
        (norm(residual)>2e-6*max(1.,Z.max()),'STORAGE'),
        (d['tail'].max()>CAUTION,'SPECTRAL_TAIL'),
        (d['min_weight'].min()<0 or norm(d['detJ']-1)>1.e-4,'MATERIAL'),
        (h*d['speed'].max()>1.5 or h*nu*g.q.max()>2.,'CFL'),
        ((np.diff(E)>1e-11).any() or (np.diff(d['cost'],axis=0)<-1e-12).any(),'MONOTONICITY'),
        (instant.max()>1+1e-9 or integral>budget+1e-7,'LATTICE_BUDGET')]:
        if condition:
            flags.append(label)
    return dict(errors=errors,closure=norm(residual),flags=flags,max_tail=float(d['tail'].max()),
                max_volume_error=norm(d['detJ']-1),maximum_ratio=float(instant.max()),
                lattice_constants=c,positive_integral=integral,energy_budget=float(budget))


def controls(lanes,spatial,indices,windows,grids,nu):
    reports,flags = {},[]
    for role,aligned_data in aligned(lanes).items():
        stride = 2 if role=='time' else 1
        data = lanes[role]
        report = trajectory(data,grids[role],nu,DT/stride)
        need(set(spatial[role])=={str(i) for i in indices} and len(indices)>=2,
             'missing critical control')
        report['local'] = {str(i):details(data,spatial[role][str(i)],i*stride,nu) for i in indices}
        if max(max(e.values()) for e in report['local'].values())>2e-8:
            report['flags'].append('LOCAL_CLOSURE')
        base = lanes['base']['storage']
        error = norm(aligned_data['storage']-base)/max(1.,norm(base))
        report['storage_spread'] = error
        if error>.02:
            report['flags'].append('GRID_SPREAD')
        reports[role] = report
        flags.extend(role+'/'+flag for flag in report['flags'])
    need(len(windows)==len(indices),'missing adaptive windows')
    for w in windows:
        if w['field_error']>2e-6:
            flags.append('STEP_WINDOW')
    return dict(status='REFINE' if flags else 'PASS',flags=flags,lanes=reports)
