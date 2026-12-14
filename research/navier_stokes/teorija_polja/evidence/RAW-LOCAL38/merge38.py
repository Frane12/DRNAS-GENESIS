"""Combine reproducible local pressure, bracket and grid diagnostics."""
from pathlib import Path
import json
from fractions import Fraction as F
HERE=Path(__file__).resolve().parent
def read(name):return json.loads((HERE/(name+'.json')).read_text())

def main():
    keys=['Turn-128-30','Turn-192-60','Turn-320-60']
    brackets=[read('bracket-'+key) for key in keys]
    pressure=[read('pressure-'+key) for key in keys[:2]]
    grids=[read('grid-'+s) for s in ('24-30','32-30','32-60','48-60')]
    L=max(F(x['left']) for x in brackets)
    R=min(F(x['right']) for x in brackets)
    assert 0<L<R<F(9,500)
    for r in grids:
        assert float(L)<r['peak']['t']<float(R)
        for tag in ('initial','peak','final'):
            z=r[tag]
            assert z['identity_error']<1e-8
            assert abs(z['net']-(z['P']-z['dissip']))<1e-9
    for p in pressure:assert F(p['summary']['min_excess'])>4
    o=dict(brackets=brackets,pressure=pressure,numerical=grids)
    (HERE/'diagnostics.json').write_text(json.dumps(o,indent=2,sort_keys=True)+'\n')
    print('validated',len(grids),'grids',len(brackets),'brackets',len(pressure),'pressure bounds')
if __name__=='__main__':main()
