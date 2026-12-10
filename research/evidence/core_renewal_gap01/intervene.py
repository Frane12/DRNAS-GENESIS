"""Restart the same unforced periodic trajectory with energy-preserving phase changes."""
import argparse
import csv
import hashlib
from pathlib import Path
import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('driver', type=Path)
    parser.add_argument('source', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--n', type=int, required=True)
    parser.add_argument('--nu', type=float, choices=(.02,.04), required=True)
    parser.add_argument('--dt', type=float, default=.0025)
    parser.add_argument('--probe', action='store_true')
    args = parser.parse_args()
    args.output.parent.mkdir(exist_ok=True, parents=True)
    src = args.driver.read_text()
    assert hashlib.sha256(src.encode()).hexdigest() == '14d7ca3156144492241f60749d0ecf71cfc2c2a04191330c49ae7c73ef7a8dbc'
    helpers = {}
    exec(src.split('p=argparse.ArgumentParser(description=__doc__)')[0], helpers)
    g = helpers['load_field'](args.source,args.n,False,args.output.parent)
    q = g['q']
    nu = args.nu
    dt = args.dt
    start = 1.25 if nu == .02 else 1.30
    end = 1.5
    first = round(start/dt)
    last = round(end/dt)
    assert abs(first*dt-start)<1.e-12 and abs(last*dt-end)<1.e-12
    def rhs(u):
        n,vmax=g['nonlinear'](u)
        assert vmax*dt*args.n/(2*np.pi)<.75
        return n - nu*q*u
    def step(u):
        k1=rhs(u)
        k2=rhs(u+dt*k1/2)
        k3=rhs(u+dt*k2/2)
        k4=rhs(u+dt*k3)
        return g['project'](u+dt*(k1+2*k2+2*k3+k4)/6)
    def density(u):
        e,_=g['densities'](u)
        return e, float(.5*(q*e).sum())
    U=g['U']
    e_initial,z_initial=density(U)
    q_initial=float((q*q*e_initial).sum())
    probes=[]
    def snapshot(state,tick):
        if args.probe:
            from capacity import probe
            probes.append(dict(t=dt*tick,**probe(state,nu,z_initial,q_initial,g['V'])))
    requested={round(t/dt) for t in (0.,.9,1.1,1.2,1.25,1.3,1.4,1.5)}
    history=0.
    for j in range(first):
        if j in requested: snapshot(U,j)
        _,z=density(U)
        history=max(history,z)
        U=step(U)
    e0,z0=density(U)
    history=max(history,z0)
    # Both flips are chosen on the archived wave-number boundaries and act only once.
    cases={'unchanged':np.ones_like(q),'flip_2_to_4':np.where((q>4)&(q<=16),-1,1),
           'flip_4_to_8':np.where((q>16)&(q<=64),-1,1)}
    with args.output.open('w') as stream:
        writer=csv.writer(stream)
        writer.writerow(['case','t','E','Z','Q','W','historical_Z','Qtail'])
        for case,sign in cases.items():
            state=U*sign
            assert np.array_equal(density(state)[0],e0)
            for j in range(first,last+1):
                if case=='unchanged' and j in requested: snapshot(state,j)
                n,_=g['nonlinear'](state)
                e,f=g['densities'](state,n)
                Q=float((q*q*e).sum())
                writer.writerow([case,j*dt,float(e.sum()/2),float((q*e).sum()/2),Q,
                                 float((q*f).sum()),history,float((q*q*e)[q>=(args.n/4)**2].sum()/Q)])
                if j<last:
                    state=step(state)
            stream.flush()
    if probes:
        with args.output.with_suffix('.probe.csv').open('w') as stream:
            writer=csv.DictWriter(stream,fieldnames=probes[0]);writer.writeheader();writer.writerows(probes)


if __name__=='__main__':
    main()
