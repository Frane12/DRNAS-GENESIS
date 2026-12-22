"""Resolution/extended-window adapter. Reuses all VISCOUS12/PHYSICAL13 diagnostics."""
import json, csv, sys
from pathlib import Path
import numpy as np
import viscous_response12 as v12

class PrefixNodes:
    """Replace only the main duration grid, not the underlying NumPy module."""
    def __init__(self): self.prefix=None; self.engine=None
    def __getattr__(self,key): return getattr(np,key)
    def linspace(self,start,end,count):
        p=self.prefix
        if start==0 and p is not None and end>=p:
            n=(count-1)*12//18
            if end==p:return np.linspace(start,p,count)
            if (count-1)*12%18!=0 or n not in (2,288):
                raise ValueError('Require tau=18 and 432 matched steps (or 3 smoke steps).')
            return np.concatenate((np.linspace(0,p,n+1),np.linspace(p,end,count-n)[1:]))
        return np.linspace(start,end,count)

def augment(measure,grid):
    def wrapped(u,nu,b,threshold,*extra):
        g=grid.engine;k2=g['K2']
        stock=k2*np.sum(abs(u)**2,axis=0)
        epsilon=float(nu*np.sum(stock));eta=(nu**3/epsilon)**.25 if epsilon>0 else None
        tail=(k2>=(.8*b)**2)&g['mask']; moments=[]; fractions=[]
        for j in range(3):
            f=stock*k2**j;m=float(np.sum(f));moments.append(m)
            fractions.append(float(np.sum(f[tail]))/m if m else 0.)
        rows=measure(u,nu,b,threshold,*extra)
        for r in rows:
            r.update(kmax_axis=b,kolmogorov_epsilon=epsilon,kolmogorov_eta=eta,
                kmax_eta=b*eta if eta is not None else None,
                enstrophy_tail=fractions[0],dissipation_tail=fractions[1],high_derivative_tail=fractions[2],
                total_Q=r['Q']+r['Bfar']/r['Z']**2,near_active=r['Q']>0,
                tangent_projection_gap=r['g_full_frozen']-r['g_projected'],
                **{f'spectral_moment_{j+1}':x for j,x in enumerate(moments)})
        return rows
    return wrapped

def report(out,grid):
    rows=[]
    with (out/'local-temporal.csv').open() as fh:
        for x in csv.DictReader(fh):
            rows.append({k:float(q) for k,q in x.items() if q not in ('','True','False')})
    prefix=[x for x in rows if x['t'] <= grid.prefix+1e-14]
    def global_budget(seq):
        r=v12.integrate([dict(x,Q=x['total_Q'],Qfar=0.) for x in seq])['0.25']
        return dict(Jplus=r['Jnear'],right_censored=bool(r['episodes'] and r['episodes'][-1]['right_censored']),
                    peak_Z=max(x['Z'] for x in seq),T=seq[-1]['t'])
    d=dict(prefix_T=grid.prefix,prefix_samples=len(prefix)//2,prefix_budgets=v12.integrate(prefix),
           global_prefix=global_budget(prefix),global_full=global_budget(rows),
           resolution={k:max(x[k] for x in rows) for k in ('enstrophy_tail','dissipation_tail','high_derivative_tail')},
           min_kmax_eta=min((x['kmax_eta'] for x in rows if 'kmax_eta' in x),default=None),
           max_tangent_projection_gap=max(abs(x['tangent_projection_gap']) for x in rows))
    (out/'brake-refine15.json').write_text(json.dumps(d,indent=2,allow_nan=False))
    print(json.dumps(d,allow_nan=False),flush=True)

def main():
    grid=PrefixNodes();engine=v12.engine
    def capture(path):
        g=engine(path);grid.engine=g;grid.prefix=(2*g['duration']/3)
        # Reconstruct former tau=12 arithmetic order, not a rescaled endpoint.
        if float(g['tau_end'])==18: grid.prefix=12*g['ell']/g['U']
        return g
    v12.engine=capture; v12.measure=augment(v12.measure,grid);v12.np=grid
    out=Path(sys.argv[sys.argv.index('--out')+1])
    v12.main()
    report(out,grid)
if __name__=='__main__':main()
