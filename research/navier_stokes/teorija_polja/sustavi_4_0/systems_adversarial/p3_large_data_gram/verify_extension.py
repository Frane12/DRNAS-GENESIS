"""Directed rational majorants for the new examples, then regression tests."""
from fractions import Fraction as F
import json
from pathlib import Path


def upper(eta, length, eps):
    # 3.660 > 7^(2/3), 2.520 > 4^(2/3), 1.465 > pi^(1/3).
    h, p, c = map(F, ('3.660', '2.520', '1.465'))
    assert h**3 > 49 and p**3 > 16 and c**3 > F(22, 7)
    k = h*eta/4
    root = int(round(length**(1/3)*1000))
    while root**3 > length*10**9:
        root -= 1
    assert root > 0
    b = p*c*eta**2/(40*F(root, 1000)**2)
    term, total = F(1), F(0)
    for n in range(81):
        total += term*(eps+b*F(5, 5+3*n))
        term *= k/(n+1)
    assert k < 82
    return total + term*(eps+b)/(1-k/82)


for a, length, eps, limit in [(2, 125, '.79', '4.98'), (4, 1000, '.12', '4.88'),
                               (10, 10**7, '0', '.32'), (1, 1000, '1.99', '4.98')]:
    bound = upper(a, length, F(eps))
    print(a, length, eps, float(bound))
    assert bound < F(limit) < F('4.99')

data = json.loads(Path(__file__).with_name('windows.json').read_text())
assert len(data) == 3
for d in data:
    assert d['action'] > 0
    for mode in range(2):
        last = 0
        for n in (1, 2, 4, 8, 16, 32):
            a, b = d['windows'][str(n)][mode]
            assert last <= a <= 1 and abs(a-b) < .001
            last = a
for d in data[1:]:
    assert abs(d['windows']['1'][0][0]-.3651) < .0002
    for n, rows in d['windows'].items():
        for i in range(2):
            assert abs(rows[i][0]-data[-1]['windows'][n][i][0]) < .001
print('OK')
