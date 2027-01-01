"""Read-only objective JOJO and joint energy/vorticity checks on an existing ledger.

Nothing in this pass can fit a predictor, request a new velocity field or
promote the continuum scope. The executable numerical checks use the measured
Galerkin spectrum. The proof on the full continuum is bound separately.
"""
import sys
from pathlib import Path
import simultaneous_run as worker
import numpy as np
from fluid3d.simultaneous import check
from fluid3d.simultaneous.experiments import ROLES,setup
from fluid3d.simultaneous.flow import need,norm
from fluid3d.simultaneous.jojo import TRACE
from fluid3d.simultaneous.lane import plan
from fluid3d.simultaneous.store import read,save,sha,digest

JOINT = worker.BASE.with_name('JOJO_OBJECTIVE_GLOBAL_FLUID.md')
PIN = '53e9b7cbfad65d2f4dccb7980e12e781dfee80ef220cf19d55b8efb67e715d86'


def tight_local(frame,values,i,nu):
    errors = check.details(values,frame,i,nu)
    # Scale each ordered local balance by its actual storage and signed terms.
    # This catches a small lost projection even if the global account cancels it.
    ratios = {}
    for key in ('E','Z'):
        a = np.asarray(frame[key])
        residual = np.abs(a[:,:,1]-a[:,:,2:].sum(axis=2))
        scale = np.maximum(1.,np.abs(a).sum(axis=2))
        ratios[key] = norm(residual/scale)
    need(max(ratios.values())<=4096*np.finfo(float).eps,'unclosed local signed work')
    need(max(errors.values())<=2e-10,'tensor ledger audit')
    return max(ratios.values())


def cumulative(data,g,nu):
    """Trapezoid of the per-band maximum. No independent prices are added."""
    E = TRACE(data['storage'][:,0]).sum(1)
    rates = data['rates']
    q = np.stack([rates[:,[0,1,3]].sum(1),rates[:,[4,5,7]].sum(1)],axis=1)
    eig = np.linalg.eigvalsh(q)
    c = np.sqrt(np.stack([g.pool@g.invq,g.pool@g.q]))
    need(not np.any(abs(eig[:,c==0])>1.e-13),'nonzero work in empty band')
    budget = 2*np.sqrt(2)/(3*nu)*(E[0]**1.5-E[-1]**1.5)
    Z = TRACE(data['storage'][:,1]).sum(1)
    result = {}
    for kind,a in [('positive',eig.clip(min=0)),('nuclear',abs(eig))]:
        weighted = np.divide(a.sum(-1),c,out=np.zeros_like(q[...,0,0]),where=c!=0)
        price = weighted.max(axis=1)
        ratio = np.linalg.norm(price,axis=1)/(2*np.sqrt(2*E)*Z)
        area = np.sum(np.diff(data['t'])[:,None]*(price[:-1]+price[1:])/2,axis=0)
        need(ratio.max()<=1+1e-10 and np.linalg.norm(area)<=budget+1e-8,'joint spectral bound')
        result[kind] = dict(sampled_max=float(ratio.max()),integrated_ratio=float(np.linalg.norm(area)/budget))
    return result


def returns(data,peak,low,end):
    """A signed trace recross leaves the other eigenvalues unconstrained."""
    t = data['t']
    m = data['storage'][:,:,2:].sum(2)
    diff = m-m[peak]
    eig = np.linalg.eigvalsh(diff)
    def first(ok):
        candidates = np.flatnonzero(ok[low+1:end+1])
        if not len(candidates):
            return None
        j = int(low+1+candidates[0])
        return dict(bracket=t[[j-1,j]],spectrum=eig[j],previous=eig[j-1])
    return dict(peak=float(t[peak]),trough=float(t[low]),trace_Z=first(TRACE(diff[:,1])>=0),
                PSD_Z=first(eig[:,1,0]>=0),PSD_E=first(eig[:,0,0]>=0),
                PSD_both=first((eig[:,:,0]>=0).all(1)))


def objective(folder,receipt):
    path = folder/'ledger.json.gz'
    need(sha(path)==receipt['ledger'],'changed physics ledger')
    d = read(path)
    spec = d['spec']
    cycles = [ev for ev in d['events'] if ev['kind']=='cycle' and ev['receiver']=='high']
    result = {}
    for role in ROLES:
        values = {k:np.asarray(v) for k,v in d['lanes'][role].items()}
        g,_ = setup(spec,plan(spec,role)[0])
        stride = 2 if role=='time' else 1
        worst = max(tight_local(d['local'][role][str(i)],values,i*stride,spec['nu']) for i in d['indices'])
        hits = [returns(values,*(ev[k]*stride for k in ('peak','trough','end'))) for ev in cycles]
        result[role] = dict(ordered_pair_error=worst,joint=cumulative(values,g,spec['nu']),hits=hits)
    return result


def inspect(root,index):
    need(sha(JOINT)==PIN,'unreviewed joint bound')
    summary = read(root/f'round-{index:04}/result.json')
    source = digest(worker.binding())
    need(summary['source']==source,'changed simultaneous source')
    results = {}
    for key,case in summary['results'].items():
        receipt = case['receipt']
        folder = root/'cases'/digest(dict(spec=receipt['spec'],source=source))
        results[key] = objective(folder,receipt)
    hits = results['control']
    for role in ROLES:
        need(hits[role]['hits'],'missing real drop and recovery')
        event = hits[role]['hits'][0]
        need(event['trace_Z'] and event['PSD_Z'] and event['trough']>event['peak']
             and event['trace_Z']['spectrum'][1,0]<0,'missing directional contrast')
    return dict(status='PASS',scope='sampled tensor checks only',derivation=PIN,
                source=sha(Path(__file__)),result=digest(summary),cases=results,regularity_all_data='OPEN')


if __name__=='__main__':
    root,index,output = sys.argv[1:]
    result = inspect(Path(root),int(index))
    save(Path(output),result)
    print('PASS • objective recross and joint tensor work • OPEN',flush=True)
