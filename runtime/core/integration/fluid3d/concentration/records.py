"""Chronological integration. Separate endpoint, quadrature and truncation tests."""
from geometry import *
from scipy.integrate import simpson,trapezoid

def read(folder):
    return [json.loads(p.read_bytes()) for p in sorted(folder.glob('state*.json'))]

def blocks(rows):
    hits=[0]+[i for i,d in enumerate(rows) if d['event']]
    if len(hits)!=3 or hits[-1]!=len(rows)-1:
        raise ValueError('incomplete records')
    return [rows[a:b+1] for a,b in zip(hits,hits[1:])]

def report(rows,rule):
    t=np.array([r['t'] for r in rows])
    def col(k):return np.array([r[k] for r in rows])
    def integrate(v):return rule(v,x=t,axis=0)
    C,M,F=map(col,['C','M','F'])
    mass=integrate(C*M)
    weighted=integrate(F*C*M)
    dE=rows[0]['E']-rows[-1]['E']
    ratio=weighted/mass
    eta2=integrate(C*M*np.maximum(col('eta'),0)**2)/mass
    zones=[r['zones'] for r in rows]
    dk=col('kinetic')[-1]-col('kinetic')[0]
    out=dict(times=t[[0,-1]],energy=dE,energy_error=integrate(M)-dE,
             mass=mass,weighted=weighted,ratio=ratio,eta2=eta2,
             chi_effective=ratio/eta2 if eta2>0 else None,
             chi=integrate(C*M*col('chi'))/mass,
             m_fraction=NU*integrate(col('m'))/dE,
             dK=np.linalg.eigvalsh(dk),dZzones=np.subtract(zones[-1]['Z'],zones[0]['Z']),
             zone_Z_error=max(abs(np.sum(a['Z'])-z)/z for a,z in zip(zones,col('Z'))),
             dlog=np.log(C[-1]/C[0]),tail=max(col('tail')))
    if 'rates' in rows[0] and 'full' in rows[0]:
        p=np.array([r['rates']['projected']['logC'] for r in rows])
        out.update(cov=integrate(col('cov')),full=integrate(col('full')),projected=integrate(p),
                   difference=integrate(col('full')-p),endpoint_error=integrate(p)-out['dlog'])
    return out

def summary(rows):
    return [{name:report(chunk,rule) for name,rule in [('simpson',simpson),('trapezoid',trapezoid)]}
            for chunk in blocks(rows)]

if __name__=='__main__':
    import sys
    for name in sys.argv[1:]:
        data=read(Path(name))
        print(name)
        for block in summary(data):
            d=block['simpson']
            print({k:np.round(d[k],9).tolist() for k in ('mass','weighted','ratio','eta2','chi_effective','chi','dlog','m_fraction','dK','dZzones','difference','cov') if k in d})
