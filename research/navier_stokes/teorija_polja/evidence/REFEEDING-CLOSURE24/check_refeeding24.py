from fractions import Fraction as F
import json
# Piecewise-linear unit pulses, disjoint supports. A smooth bump alternative
# keeps the convergence properties; triangular integrals are exact.
rows=[]
for n in range(1,41):
 widths=[F(1,2**k) for k in range(1,n+1)]
 clock=sum(widths);I=sum(w/2 for w in widths); J=sum(w/3 for w in widths)
 assert 0<clock<1 and I<F(1,2) and J<F(1,3)
 assert n==sum(F(1) for w in widths)
 rows.append(dict(n=n,clock=str(clock),I=str(I),J=str(J),positive_variation=n))
# Phase-independent Gronwall Young conjugate residual exponent k^(3/2).
assert F(7,6)/(1-F(1,3))==F(7,4)
# Known cutoff-compatible instantaneous total active seed and derivative.
nu=F(1,16);P=F(1,4);D=F(3);Z=F(1)
Pp=F(1,2)-nu;Dp=F(3,2)-10*nu
H=P-nu*D; Fp=(Pp-nu*Dp)/Z**3-2*H*H/Z**4
assert H==F(1,16) and Fp==F(3,8)
print(json.dumps(dict(scope='SCALAR_RELAXATION_ONLY_AND_KNOWN_EXACT_ACTIVE_JET',
                      last=rows[-1], F='1/16',F_tau='3/8'),indent=2))
