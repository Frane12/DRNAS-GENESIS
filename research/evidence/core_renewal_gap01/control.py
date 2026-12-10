"""A concentrated 3-D control for testing instantaneous absorption."""
import argparse
import csv
from pathlib import Path
import numpy as np
from capacity import probe
from strain_tail import localized_initial


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('driver',type=Path);parser.add_argument('source',type=Path);parser.add_argument('out',type=Path)
    args=parser.parse_args()
    helpers={}
    exec(args.driver.read_text().split('p=argparse.ArgumentParser(description=__doc__)')[0],helpers)
    rows=[]
    for n in (48,64):
        g=helpers['load_field'](args.source,n,False,args.out.parent)
        original=localized_initial(n,g['U'])
        for phase in (1,-1):
            U=original*np.where(abs(g['K'][0])>=5,phase,1)
            e,_=g['densities'](U);q=g['q']
            z0=float((q*e).sum()/2);q0=float((q*q*e).sum())
            row=probe(U,.02,z0,q0,g['V'])
            assert row['high_rate']>0
            rows.append(dict(n=n,phase=phase,**row))
    for phase in (1,-1):
        a,b=[r for r in rows if r['phase']==phase]
        assert all(np.isclose(a[k],b[k],rtol=1.e-9,atol=1.e-9) for k in a if k!='n')
    with args.out.open('w') as stream:
        writer=csv.DictWriter(stream,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)


if __name__=='__main__':
    main()
