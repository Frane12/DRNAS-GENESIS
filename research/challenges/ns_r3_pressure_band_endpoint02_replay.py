"""Independent exact pre-admission replay; no PDE trajectory or SAT decision."""
from fractions import Fraction as Q
import json
from collections import Counter

c = Counter()
for L in (Q(1, 7), Q(3, 5), Q(1), Q(11, 3), Q(16)):
    for i in range(401):
        m = Q(i, 50)*L
        # Integrate the positive part over the actual nonempty interval.
        hi = min(m, 2*L)
        J = (m*(hi-L)-(hi*hi-L*L)/2) if hi > L else Q(0)
        dJ = max(Q(0), hi-L)
        B = dJ-J/m if m else Q(0)
        target = (hi*hi-L*L)/(2*m) if m>L else Q(0)
        assert 0 <= J <= m*m/6 and B == target
        assert 0 <= B <= min(3*m/8, 3*L/4)
        if m == 3*L:
            assert 6*J == m*m
        c['band_integral'] += 1
    assert L*(3*L)-Q(3,2)*L*L == (3*L)**2/6
    assert L*(3*L) > (3*L)**2/6  # missing intercept is rejected
    c['negative_intercept'] += 1

# Fractional powers are avoided by raising the positive inequality to 3p.
for p in range(3, 161):
    zmax = Q(2)**(p-3)
    for ratio in (Q(1), Q(3,4), Q(5,8)):
        z = max(Q(1), zmax*ratio)
        assert p**3*z**4 <= 6**(3*p)
        # Dimensions of p*E^(1/3)*mu^(2-2/p)*L^(-2/3+2/p).
        a, b = 2-Q(2,p), -Q(2,3)+Q(2,p)
        assert Q(1,3)-a-b == -1 and 3*(a+b) == 4
        assert a/3+b == Q(4,3*p)
        c['low_endpoint'] += 1
    assert p**3*zmax**4 >= p**3  # loss grows if the logarithmic denominator is omitted
    c['no_log_control'] += 1

for e in range(-4, 5):
    for nu in range(-3,4):
        for k in range(8):
            E, N, z = Q(2)**e, Q(2)**nu, Q(2)**(9*k)
            L=N**3/E*z
            R=E/N**2*Q(2)**(-3*k)
            old=E/N**2*Q(2)**(-2*k)
            assert E**5/(R**12*L**4)==(N**4/E)**3
            assert old/R==2**k
            c['far_scaling'] += 1

for a in (Q(7,18), Q(5,12), Q(1,2), Q(1)):
    power=4*a-Q(4,3)
    assert power>0 and power-power/2>0
    c['above_endpoint_control'] += 1

# Pressure shifts depending only on speed cancel on a zero-mean finite level group.
# This is a finite analogy to div(u Phi(m)) and not a Poisson computation.
for L in range(1,33):
    for m in range(L+1, 3*L+1):
        B=Q(min(m,2*L)**2-L*L,2*m)
        vals=(Q(2),Q(-5),Q(3))
        assert sum(B*(-Q(m*m,3))*g for g in vals)==0
        assert sum(B*p*g for p,g in zip((1,2,4),vals))!=0
        c['speed_shift'] += 1

print(json.dumps(dict(c),sort_keys=True))
print('PASS: exact arithmetic only; native_CORE=NOT_RUN; universal_regularity=UNKNOWN')
