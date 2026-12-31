"""Cross-check the quadrupole certificate via polynomial coefficient extraction.
Also check the full numerical tables without solving the ODEs again."""
from pathlib import Path
from itertools import product
from math import prod
from fractions import Fraction
import sympy as sp
import json
assert __debug__
if __import__('sys').flags.optimize:raise ValueError('Run without -O')
def hessian(v):
    x,y,z=sp.symbols('x y z')
    n=sp.Matrix([x,y,z]);s=sp.expand(n.dot(n))
    l=1/sp.sqrt(s)
    potential=sp.diff(l,z,2)
    f=sp.Matrix([potential.diff(a) for a in n])
    w=f.jacobian(n)
    r2=sum(a*a for a in v)
    H=f.subs(dict(zip(n,v)))*r2**sp.Rational(7,2)
    # grad(partial_zz N) is homogeneous of degree -4, then |v|^3 row scaling
    D=w.subs(dict(zip(n,v)))*r2**sp.Rational(9,2)
    return tuple(map(int,H)),[[int(D[i,j]) for j in range(3)] for i in range(3)]
def differentiate(H,D,p):
    vals=[]
    for a in range(p+1):
        for b in range(p-a+1):
            powers=[a,b,p-a-b]; value=0
            for i in range(3):
                if not powers[i]:continue
                for j in range(3):
                    factors=[1,0]
                    for k in range(3):
                        for _ in range(powers[k]-int(i==k)):
                            factors=[factors[0]*H[k],factors[1]*H[k]+factors[0]*D[k][j]]
                    if j==i:value+=powers[i]*factors[1]
            vals.append(value)
    return vals
from functools import lru_cache
hessian=lru_cache(None)(hessian)
for result in json.loads(Path('quadrupole.json').read_text()):
    power=result['p']
    rows=[differentiate(*hessian(tuple(v)),power) for v in result['points']]
    d=sp.Matrix(rows).det(method='domain-ge')
    assert d==int(result['determinant']) and d!=0
    print(power,len(rows),'determinant nonzero, decimal digits',len(str(abs(d))))
H,D=hessian((0,0,1))
assert sum(H[i]*H[j]*D[i][j] for i,j in product(range(3),repeat=2))==864
groups=[json.loads(Path('terminals_%s.json'%tag).read_text()) for tag in ('6_96_16','9_144_24','12_224_32')]
for rows in groups:
    assert [r['T'] for r in rows]==[4,6,8,12]
    for r in rows:
        assert .9999<r['fraction']<=1.0000001
        assert r['err1']<1e-10 and r['err2']<1e-10 and r['max_duality']<1e-10
        assert r['scaled_C3prime']>0 and r['scaled_C3second']<0
        assert all(-1e-12<v<=1+1e-12 for v in r['fractions_lost'].values())
    assert rows[-1]['fractions_lost']['faster']<1e-9 and rows[-1]['fractions_lost']['slower']>1-1e-9
    assert rows[0]['fractions_lost']['raw_tiny']<.002 and rows[-1]['fractions_lost']['raw_tiny']>.9999
for r,q in zip(groups[1],groups[2]):
    assert abs(r['fraction']-q['fraction'])<1e-7
    assert max(abs(r['fractions_lost'][k]-q['fractions_lost'][k]) for k in r['fractions_lost'])<1e-6
print('PASS: 3 exact determinants, p3 axis, 12 terminal tests, C3 and C3-prime closure')
for rows in groups:
    for r in rows:
        assert 0<r['fractions_lost']['measured']<1e-4
        assert r['raw_tiny_residual']>r['measured_residual']>0
best=groups[-1][-1]
assert 7.47e-20 < best['raw_tiny_residual'] < 7.49e-20
assert 9.56e-5<best['fractions_lost']['measured']<9.57e-5
ranks=json.loads(Path('rank.json').read_text())
assert [r['K'] for r in ranks]==[8,24,48]
for a in ranks:
    u=a['rows']
    assert [r['h'] for r in u]==[1e-3,1e-4,1e-5,1e-6]
    for r in u:
        assert abs(r['lambda_over_h2']/a['kappa']-r['ratio'])<1e-12
        assert r['projected_fraction']>=0
    assert u[-1]['projected_fraction']<1e-11
    assert abs(u[-1]['ratio']-1)<1e-4
    assert u[-1]['W_relative_L2']<2e-4
    assert all(abs(r['ratio']-1)>abs(q['ratio']-1) for r,q in zip(u,u[1:]))
assert abs(ranks[-1]['rows'][-1]['ratio']-.999932)<1e-6
print('PASS: measured ridge loss, signed residual and 12 endpoint rank tests')
