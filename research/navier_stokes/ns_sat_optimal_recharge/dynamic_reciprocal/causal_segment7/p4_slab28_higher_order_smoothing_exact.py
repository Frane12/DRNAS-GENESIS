#!/usr/bin/env python3
"""Exact higher-order error majorants on the accepted P4 final slab.
Source: GitHub Actions run 51943598643, job 160599488947, SEGMENT_BEGIN/ACCEPTED index 28.
Parent exact checkpoint artifact 17911344344 sha256 542e6ee4cc83d7025b42fa5c5a5429b4b2bf4e75ffc164c56dc84d92dc47be12.
No new PDE discretization, no reset, no reuse of the physical D3 budget.
All norms below on normalized 2pi periodic domain: E=||e||2, X=||De||2,
Y=||D^2 e||2=||Delta e||2, W=||D^3 e||2=||D Delta e||2,
S=||D^4 e||2. e=u-v is difference to actual finite P4 center.
PDE regularity already certified on this finite slab by accepted H1 propagation.

Proof constants:
For any tensor f with zero mean, Fourier max-coordinate shell m contains
24m^2+2<=26m^2 points. Splitting at N=ceil(||D2 f||/||Df||),
sum_{m<=N} 1/m^2 per lattice points <=26N and sum_{m>N}<=26/N.
Thus ||f||inf <= sqrt(26)(sqrt(2)+1)sqrt(||Df|| ||D2f||)
<13 sqrt(||Df|| ||D2f||). The same holds for f=De.
Integration by parts in int |Df|^4 shows
||Df||4^2 <= 3||f||inf ||D2f||2 (Frobenius tensor norms; Plancherel).
For v divergence-free, e divergence-free, pressure cancels in each
derivative-tested energy. Residual r is the full projected residual.
Write Vj=||D^j v||inf (also bounds ||Delta v||inf etc by Fourier moments),
rj=||D^j r||2.

H1: transport by v+e cancels; the three remaining center contractions
are <=2 V1 X^2+V2 E X. Self-convection after differentiating is
<= ||De||_3^3 <= X ||De||4^2 <=39 X^(3/2) Y^(3/2).
Residual contributes r1 X. Maximizing a*y^(3/2)-(nu/2)y^2
gives 27a^4/(32nu^3). Hence
 nu int_[a,a+d] Y^2 <= X(a)^2 + 2d[2V1 X^2+V2EX+r1X+
                            27*39^4 X^6/(32nu^3)].
There exists an actual tau in this window at which Y^2 <= RHS/(nu*d).

H2: expand D^2(v.De), D^2(e.Dv) with ordered tensor derivatives.
The transport v.D(D^2e) cancels; center mixed terms <=3 V1 Y^2+
3 V2 XY. The top e.D(D^2v) integrates by parts (div e=0) against
D^2e and costs <=V2 E W. Self term can be integrated once and
estimated via ||D(e.De)||2 <=4||e||inf Y <=52 sqrt(X)Y^(3/2).
Residual costs r1 W. Thus (1/2)(Y^2)' +nu W^2 <=
3V1 Y^2+3V2 XY+(V2E+r1+52sqrt(X)Y^(3/2))W.
After optimizing W and using 2XY<=X^2+Y^2, if Y<=R,
 (Y^2)' <= A*(Y^2)+B,
 A=6V1+3V2+2704 XR/nu, B=3V2 X^2+(V2E+r1)^2/nu.
For step h with Ah<1, (y0+Bh)/(1-Ah) is an upper envelope,
strict bootstrap if <R^2. The same H2 identity with half the viscous
square retained gives nu int W^2 <= y(a)+d[6V1R^2+6V2XR+
          (V2E+r1+52sqrt(X R^3))^2/nu].

H3: use full ordered D^3 tensor in the energy; v and e transport
cancel exactly. Product rule binomial coefficients 1,3,3,1 give
center contributions <=4 V1 W^2+6 V2 YW+4 V3 XW.
The top derivative e.D(D^3v) integrates by parts to V3 E S.
Self contributions are <=4 ||De||inf W^2+3||D2e||4^2 W;
apply the stated IBP to f=De, giving <=13||De||inf W^2.
Residual contributes r2 S by one IBP. Optimizing S yields
 (W^2)' <= (8V1+26||De||inf) W^2+(12V2Y+8V3X)W+
                           (V3E+r2)^2/(2nu).
Under W<=200 and Y<=.05, ||De||inf<=42 by Fourier lemma.
Use W<=(1+W^2)/2, giving rational scalar linear majorant.
All integrations use the SAME target solution and no assumed reset.
Strict first-exit bootstrap holds on each substep, including tau found
by mean value; an overlong horizon is safe for nonnegative majorants.
"""
from fractions import Fraction as F
def p(c,h): return sum(x*h**i for i,x in enumerate(c))
h=F("1/500"); d=nu=F("1/1000")
# Exact copied ledger values, not rounded floating previews.
M0=[F("291556864079/25000000000"), F("3553824428913/125000000000"), F("48317207356119/500000000000"), F("7477910475777/20000000000"), F("205924414559449/125000000000")]
M1=[F("6442050012287/250000000000"), F("13393081539417/125000000000"), F("247111513966939/500000000000"), F("246080763083171/100000000000"), F("1666429483335993/125000000000")]
M2=[F("18707211929877/250000000000"), F("121932788591361/250000000000"), F("1522807138148189/500000000000"), F("9601003360438989/500000000000"), F("15638364398918371/125000000000")]
R1=[F("12294523/1000000000000"), F("196739883/125000000000"), F("19863803633/250000000000"), F("953169427/390625000"), F("3235447471282633/500000000000"), F("11679980278303333/1000000000000"), F("11235749578906259/500000000000"), F("9418349156200267/125000000000"), F("157856828560994081/1000000000000")]
initial_X=F("10112786373/500000000000000")
final_X=F("21202074631/1000000000000000")
final_E=F("204276469/200000000000000")
J1=F("31/1000000000000")
# Tail absent throughout this segment: tail_modes=0, force_tail=False,
# all 3 remainder coefficients exactly zero. Initial max-coordinate support
# K=16; new enrichment keys are from quadratic input => K<=32 for all
# polynomial coefficients; residual_supports each exactly 32.
# Thus Euclidean K<56 on center/residual and center switch support.
V0,V1,V2=F(12),F(26),F(76)
X=F("2121/100000000");E=F("1023/1000000000")
xi=F("2023/100000000");r=F("16/1000000")
assert p(M0,h)<V0 and p(M1,h)<V1 and p(M2,h)<V2 and p(R1,h)<r
assert final_X<X and final_E<E and initial_X<xi
R=F("1/20")
g=2*V1*X**2+V2*E*X+r*X+F(27*39**4,32)*X**6/nu**3
ystart=(xi**2+2*d*g)/(nu*d)
A=6*V1+3*V2+2704*X*R/nu
B=3*V2*X**2+(V2*E+r)**2/nu
assert A*h<1
yend=(ystart+B*h)/(1-A*h)
assert yend<R**2
assert R+56*J1<F("50000002/1000000000")
print("H2_PASS",float(ystart),float(A*h),float(yend),"Y<=.05 on [.182,.183]", "terminal Y<.050000002")
# H3 positive-time window [.182,.1825], then 10 overlong substeps
# cover [.1825,.183]. Retaining half H2 viscous square:
f_cap=F("28/10000")
assert f_cap>V2*E+r and 52**2*X*R**3<(f_cap-V2*E-r)**2
F_cap=F("2/5")
assert 6*V1*R**2+6*V2*X*R+f_cap**2/nu<F_cap
d3=F("1/2000")
w2=(R**2+d3*F_cap)/(nu*d3)
assert w2<=5400
Wcap=F(200)
assert 13**2*R*Wcap<42**2
V3=56*V2;r2=56*r
g3=12*V2*R+8*V3*X
A3=8*V1+26*42+g3/2
B3=g3/2+(V3*E+r2)**2/(2*nu)
step=F("1/10000");assert A3*step<1
for i in range(10):
    w2=(w2+B3*step)/(1-A3*step)
    assert w2<Wcap**2
assert Wcap+56**2*J1<F("2000000001/10000000")
print("H3_PASS",float(A3*step),float(w2),"W<=200 on [.1825,.183]","terminal W<200.0000001")
