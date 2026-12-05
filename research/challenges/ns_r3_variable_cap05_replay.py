"""Independent exact-Fraction replay of the finite arithmetic adapter, not a PDE solver."""
import json
import sys
from fractions import Fraction as F


def exp_interval(t):
    assert 0 <= t <= 16
    term = total = F(1)
    for k in range(1, 97):
        term *= t / k
        total += term
    return total, total + 2 * term * t / 97


def test_lower(q, j):
    assert 0 <= q < 1 and j >= 0
    return q * exp_interval(1 - q + j)[1] < 1


def test_upper(q, j):
    return q * exp_interval(1 - q + j)[0] >= 1


def replay(d):
    assert d['scope'] == 'ARITHMETIC_ONLY_R3_CONDITIONAL'
    assert d['native_CORE'] == 'NOT_RUN' and d['universal_regularity'] == 'UNKNOWN'
    assert [F(r['j']) for r in d['rows']] == [F(1,16),F(1,4),F(1,2),F(1),F(2),F(4),F(33,4)]
    for r in d['rows']:
        j = F(r['j'])
        n = int(r['denominator'])
        assert n == 2**28
        lo, hi, fl, fh = (F(int(r[k]), n) for k in ('new_lower','new_upper','fixed_lower','fixed_upper'))
        assert hi-lo == F(1,n) and test_lower(lo,j) and test_upper(hi,j)
        a, b = F(0), F(1)
        for _ in range(32):
            c = (a+b)/2
            if (1-c)**2 >= j*c:
                a = c
            else:
                b = c
        e0, e1 = exp_interval(j/(1-a))
        assert fl <= a/e1 <= b/e0 <= fh < lo
        assert int(F(str(r['gain_lower_percent']))*100) == int((lo/fh-1)*10000)
    # Independently recompute the older #118 full packet residual and heat bound.
    gamma = F(1,2**24)
    delta = gamma**2
    J = 32*(1+delta)**2
    R = 32*(1+delta)*(4*gamma*(1+delta)+3*delta/gamma)
    assert J < 33 and R < F(1,50000)
    eps = F(1,10000)
    q = (eps+F(1,50000))/2
    assert q == F(3,50000) and test_lower(q,F(33,4))
    assert 2*F(int(d['rows'][-1]['fixed_upper']),2**28) < eps
    assert F(8,3)-eps > 2
    c = F(1,3)
    assert q * exp_interval(c-q+F(33,4))[1] < F(321,1000) < c
    b, visc = 2*c, 1-c
    int_y = (2/visc)*(eps+F(1,50000)+b*33/(2*visc))
    assert int_y == F(1237509,25000) and int_y+9 < 59
    assert test_lower(F(1,10),1) and test_upper(F(3,10),1)
    assert test_lower(F(999,1000),0) and test_upper(F(1),0)
    print(json.dumps({'scope':'independent rational replay only','rows':7,'packet':'PASS','boundary_controls':'PASS','native_CORE':'NOT_RUN','universal_regularity':'UNKNOWN'}))


if __name__ == '__main__':
    with open(sys.argv[1]) as f:
        replay(json.load(f))
