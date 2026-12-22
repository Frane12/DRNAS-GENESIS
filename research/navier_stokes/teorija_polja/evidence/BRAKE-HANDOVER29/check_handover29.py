from fractions import Fraction as Q
# Equality in the moment-transfer coefficient for constant alignment.
for z in range(1,7):
    for m in range(z,9):
        Z,M,a=Q(z**3),Q(m**3),Q(7,3)
        w=Q(z,m)**4
        K=Q(z,m**4)*a
        W3,W4=2*Z*a**3,2*Z*a**4
        assert w*2*Z*a*a/Z**3==6*K*W4/(3*Z*W3)
        w2=Q(z,m)**6
        assert w2<=w
e=Q(1,10)
nu=2*e/(17+25*e*e)
dp=1+e*e-10*nu*e
dd=12*e-nu*(65+125*e*e)
assert (nu,dd,dp,dp-nu*dd)==(Q(4,345),Q(149,345),Q(6889,6900),Q(472957,476100))
print("BRAKE-HANDOVER29 exact moment transfer and opening checks passed")
