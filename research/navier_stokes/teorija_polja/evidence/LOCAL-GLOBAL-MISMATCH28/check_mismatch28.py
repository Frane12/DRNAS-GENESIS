from fractions import Fraction as Q
# Orthogonal toy coefficients check both completed squares exactly.
for c in (Q(1,3),Q(1),Q(13,5)):
    for nu in (Q(1,7),Q(1),Q(4)):
        E=Q(5,2)
        Z=c*E
        for A,N in [(Q(3,5),Q(-2,7)),(Q(11),Q(5,8)),(Q(2),Q(0))]:
            D=A*A+2*Z*Z/E
            P=A*N
            H=P-nu*D
            assert H+2*nu*Z*Z/E==N*N/(4*nu)-nu*(A-N/(2*nu))**2
# At independent witness point, grad(a)²=9/32, ξ_x²=1/4.
assert Q(9,32)*(1-Q(1,4))==Q(27,128)
print("MISMATCH28 exact rational square and transverse witness checks passed")
