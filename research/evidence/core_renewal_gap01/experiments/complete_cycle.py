"""Follow the first post-trough renewal all the way to its next local maximum."""
import argparse
import csv
from pathlib import Path
import numpy as np


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('driver',type=Path);parser.add_argument('source',type=Path);parser.add_argument('out',type=Path)
    parser.add_argument('--n',type=int,required=True);parser.add_argument('--nu',type=float,required=True)
    parser.add_argument('--dt',type=float,default=.00125)
    args=parser.parse_args()
    helper={}
    src=args.driver.read_text()
    import hashlib
    assert hashlib.sha256(src.encode()).hexdigest()=='14d7ca3156144492241f60749d0ecf71cfc2c2a04191330c49ae7c73ef7a8dbc'
    exec(src.split('p=argparse.ArgumentParser(description=__doc__)')[0],helper)
    g=helper['load_field'](args.source,args.n,False,args.out.parent)
    U=g['U'];q=g['q'];dt=args.dt;nu=args.nu
    maximum=0.
    turns=0
    prev=None
    def rhs(state):
        nl,v=g['nonlinear'](state)
        assert v*dt*args.n/(2*np.pi)<.75
        return nl-nu*q*state
    with args.out.open('w') as stream:
        writer=csv.writer(stream);writer.writerow(['t','Z','Q','W','Qtail','max_Z_before_first_peak'])
        j=0
        while turns<3:
            nl,v=g['nonlinear'](U);assert v*dt*args.n/(2*np.pi)<.75
            e,f=g['densities'](U,nl);z=.5*(q*e).sum();Q=(q*q*e).sum();W=(q*f).sum()
            growth=W>nu*Q
            if prev is None: assert growth
            if prev is not None and growth!=prev: turns+=1
            if turns==0: maximum=max(maximum,z)
            writer.writerow([j*dt,z,Q,W,(q*q*e)[q>=(args.n/4)**2].sum()/Q,maximum])
            if turns==3:break
            prev=growth
            k1=nl-nu*q*U
            k2=rhs(U+dt*k1/2); k3=rhs(U+dt*k2/2); k4=rhs(U+dt*k3)
            U=g['project'](U+dt*(k1+2*k2+2*k3+k4)/6)
            j+=1
            if j%200==0: stream.flush()
            assert j*dt<10, 'first renewal still increasing at the numerical time limit'


if __name__=='__main__':
    main()
