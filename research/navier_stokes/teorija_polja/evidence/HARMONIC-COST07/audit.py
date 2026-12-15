"""Combine geometry, pressure and energy on matching sampled first passages."""
import json, sys
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicHermiteSpline
from scipy.integrate import simpson
from flow import Grid,ft
from lanes import geometry,pressure,dissipation

def controls():
    # Independent exact two-mode checks from FIELD-PRESSURE-STRETCH-EVOLUTION.
    g=Grid(24,5,.01)
    xyz=np.array(np.meshgrid(*([2*np.pi*np.arange(24)/24]*3),indexing='ij'))
    cases=[
        ([( (1,1,0),(1,-1,1),(1,-1,-2)),((0,1,0),(0,0,-1),(1,0,1))],60,176/5),
        ([( (1,-1,0),(-1,-1,1),(-1,-1,-1)),((0,0,1),(-1,-1,0),(0,-1,0))],56,-128/3)]
    for modes,S,B in cases:
        u=np.zeros_like(xyz)
        for k,a,b in modes:
            ph=np.einsum('i,i...->...',k,xyz)
            u+=2*(np.array(a)[:,None,None,None]*np.cos(ph)+np.array(b)[:,None,None,None]*np.sin(ph))
        v=g.proj(ft(u))
        row={**geometry(g,v),**pressure(g,v),**dissipation(g,v)}
        assert abs(row['stretch2']-S)<1.e-10 and abs(row['Bp']-B)<1.e-10
        assert abs(row['Pt']-S-B-row['V'])<1.e-10
    # Scalar energy-only witness Y=(1-t)^(-1/2), E(t)=2nu*sqrt(1-t), not a PDE solution.
    # For L=2^n(1+a) the exact energy losses sum to 2nu and n*loss tends to zero.
    L=1.1*2.**np.arange(60)
    costs=2*g.nu*(1/(L-.1)-1/(2*L-.1))
    assert abs(sum(costs)-2*g.nu)<1.e-14 and 60*costs[-1]<1.e-15

def analyze(path,a=.1):
    meta=json.loads((path/'meta.json').read_text())
    t,E0,Y0,div=np.array(meta['trace']).T
    nu=meta['nu']
    channels={}
    for lane in ['geometry','pressure','dissipation']:
        obj=json.loads((path/(lane+'.json')).read_text())
        assert obj['hash']==meta['hash'] and len(obj['records'])==len(t)
        for key in obj['records'][0]:
            assert key not in channels
            channels[key]=np.asarray([row[key] for row in obj['records']])
    def peak(x):
        return float(np.max(np.abs(x)))
    r=channels
    E,Y,X,P,F=[r[key] for key in ('E','Y','X','P','F')]
    checks=dict(div=peak(div),source=peak(r['source_mean']),E=peak(E-E0),
                Y=peak(Y-Y0),energy=peak(r['Et']+nu*Y),enstrophy=peak(F-P+nu*X),
                stretching=peak(P-r['pos']+r['neg']))
    assert max(checks.values())<1.e-10 and np.max(np.diff(E))<1.e-12
    if meta['eps']==0:
        assert peak(r['Bp'])<1.e-11
    R=r['Pt']-r['stretch2']-r['Bp']-r['V']
    G=r['Pt']-nu*r['Xt']
    r.update(residual=R, Fprime=G, Gpositive=np.maximum(G,0.),
             bp_pos=np.maximum(r['Bp'],0.),bp_neg=np.maximum(-r['Bp'],0.))
    energy=CubicHermiteSpline(t,E,-nu*Y)
    shifted=CubicHermiteSpline(t,Y+a,2*F)
    def hits(L):
        return [s for s in shifted.solve(L,extrapolate=False) if np.isfinite(s) and 0<=s<=t[-1]]
    def window(s,b):
        grid=np.unique(np.r_[s,t[(t>s+1.e-10)&(t<b-1.e-10)],b])
        def val(key):
            return np.interp(grid,t,r[key])
        def integ(values):
            return float(simpson(values,x=grid))
        y=shifted(grid)-a
        e=energy(grid)
        f=val('F')
        B=np.divide(np.maximum(f,0),y*(y+a),out=np.zeros_like(y),where=y>0)
        wt=nu*integ(np.maximum(f,0)/(y+a))
        we=float(np.sum(-np.diff(e)*(B[:-1]+B[1:])/2))
        cost=float(e[0]-e[-1])
        measures={k:integ(val(k)) for k in ('pos','neg','stretch2','Bp','bp_pos','bp_neg',
                                            'V','residual','Fprime','Gpositive')}
        return dict(start=float(s),end=float(b),duration=float(b-s),loss=cost,
                    viscous=nu*integ(y),balance_error=abs(cost-nu*integ(y)),
                    weighted_time=wt,weighted_energy=we,weighted_floor=nu*np.log(2)/2,
                    signed_log=2*integ(f/(y+a)),log_error=abs(2*integ(f/(y+a))-np.log(2)),
                    F_start=float(f[0]), F_end=float(f[-1]), F_residual=abs(f[-1]-f[0]-measures['Fprime']),
                    F_max_sample=float(max(f)), **measures)
    levels=[]
    s=0.
    L=float(Y[0]+a)
    while True:
        endpoints=[v for v in hits(2*L) if v>s]
        if not endpoints:
            break
        b=min(endpoints)
        last=max([s]+[v for v in hits(L) if s<v<b])
        full=window(s,b)
        final=window(last,b)
        H=max(0.,final['F_start'])+final['Gpositive']
        assert H>0 and L>a
        K=H/(L*(L-a))
        levels.append(dict(n=len(levels),L=L,full=full,last_ascent=final,
                           harmonic=(len(levels)+1)*full['loss'],H_est=H,K_est=K,
                           conditional_cost_floor_est=nu/(2*K)))
        s=b
        L*=2
    summary=dict(case=meta['case'],grid=meta['N'],M=meta['M'],dt=meta['dt'],nu=nu,
        samples=len(t),a=a,eps=meta['eps'],hash=meta['hash'],E_start=E[0],E_end=E[-1],Y_end=Y[-1],
        min_pressure=min(r['Bp']),max_pressure=max(r['Bp']),max_tail_X=max(r['tail_X']),
        max_projection_defect=peak(R),checks=checks,
        integrated_energy_error=abs(E[0]-E[-1]-nu*simpson(Y,x=t)),
        integrated_P_error=abs(P[-1]-P[0]-simpson(r['Pt'],x=t)),
        levels=levels,scope='T3 sampled Galerkin only; no continuous or universal certificate')
    (path/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    print(path.name,'passages',len(levels),'peak projection defect',peak(R),
          'losses',[x['full']['loss'] for x in levels],flush=True)

if __name__=='__main__':
    controls()
    for path in sys.argv[1:]:
        analyze(Path(path))
