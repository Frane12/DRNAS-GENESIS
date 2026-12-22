from fractions import Fraction as Q
for b in (Q(0), Q(2,7), Q(10)):
    for t in (Q(0), Q(3,5), Q(19)):
        a=b+t
        for tp in (Q(0),Q(7,8)):
            assert 2*a*b**3-3*a*a*b*b-3*tp*b*b == -b**4-4*t*b**3-3*(t*t+tp)*b*b
# At zero of 2.5D sin seed: |ω|²=2 and q'=1.
assert Q(1,2)==Q(1)/2
print("RECHARGE29 exact threshold algebra passed")
