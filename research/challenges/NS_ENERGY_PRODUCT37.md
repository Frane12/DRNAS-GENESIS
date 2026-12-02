# NS ENERGY-PRODUCT37 — invariant energy–enstrophy gate and entry obstruction

Research only, unforced smooth incompressible R3, positive constant viscosity.
Based on main 290786e4bcd9563b1471213107f91f79742b08b5 and BALANCE36 #179
(head 8133015da9cbab2ff9a223b7b862e625f28846dc), without importing unmerged code.
No production registry, NHC/NEMESIS, autonomous memory or schedule change.

## Conditional larger invariant region

Use E=||u||_2^2/2, Z=||curl u||_2^2/2, D=||grad curl u||_2^2,
P=int omega dot S omega. E'=-2 nu Z, Z'=P-nu D.
The R3 Sobolev/Betchov estimate from ORCH16 and BALANCE36 gives
P <= 2 (ZD)^(3/4). Put a=27/16. Maximizing over D>=0 gives

    Z' <= a nu^(-3) Z^3.

Indeed at Z>0 set x=(nu^4 D/Z^3)^(1/4); the inequality follows
from x^4-2x^3+27/16=(x-3/2)^2(x^2+x+3/4)>=0.
Zero enstrophy for a finite-energy solenoidal R3 field implies zero velocity.
The Fourier moment inequality E D>=2 Z^2 is also available.

Set F=E Z. Product differentiation yields

    F' <= -nu Z^2 (2-a F/nu^4).

If at an existing smooth time t0, F0 < (32/27)nu^4,
the factor L=2-aF/nu^4 is strictly positive and the region
F<=F0 is forward invariant on the existing smooth interval
(first-exit argument within the larger strict region). Consequently

    L' >= a nu^(-3) Z^2 L,
    (Z/L)' <= 0,
    Z(t) <= (2/L(t0)) Z(t0),
    integral Z^2 dt <= F0/(nu L(t0)).

The quotient derivative follows directly from Z'<=a nu^(-3) Z^3
and the displayed lower bound on L'. It does not divide by Z.
Standard H1 continuation excludes a finite maximal endpoint after
admission. In particular F0<=nu^4 gives L(t0)>=5/16 and the
explicit uniform multiplier 32/5 for Z. This is a conservative
classical energy-enstrophy smallness mechanism, not a novelty claim.
The strict boundary is not admitted by this derivation.
The admission threshold is 4096/27 times the previous stronger
immediate-damping threshold nu^4/128; the conclusions differ:
the larger region allows transient enstrophy growth.

## Conditional entry time, and why it does not solve the open problem

(E^2)'=-4 nu F. If a trajectory stays outside the small damping gate
F<=nu^4/128 on an interval, the energy-square budget decreases
at rate greater than nu^5/32. If the smooth solution survives to
t0+32 E(t0)^2/nu^5, it must have entered that small gate by then.
After entry into the larger invariant region above, smooth continuation
is already available and the eventual small-gate entry follows.
For arbitrary large data, smooth survival until this horizon is precisely
not known: an earlier finite maximal endpoint has not been ruled out.

Even the full scalar inequalities cannot exclude such an endpoint.
For 0<=t<1, nu=1, r=sqrt(1-t), choose E=4c r, Z=c/r, c=1,
D=(81/16)Z^3 and P=Z'+D. Then E'=-2Z, Z'=P-D,
ED>=2Z^2 and P^4<=16(ZD)^3, but F=4, Z tends to infinity and E
tends to zero. This explicit scalar relaxation is NOT a velocity
field or a PDE singularity. For c=1/2 the same construction
violates the production bound (negative control). For c>=1 it
satisfies the inequalities, by exact homogeneous scaling of
the bound. Thus an additional PDE-specific signed transfer,
geometric or pressure constraint is needed for arbitrary-data entry.

## Executable tests

72 exact compact H1 initial-moment cases from the existing ORCH15
polynomial potential, with two viscosities, six concentration scales,
and a dyadic amplitude grid around the sufficient gate; include
fixed-energy concentration controls. Do not equate these initial
moments with a smooth trajectory. 60 synthetic local moment cases
test the algebraic inequality, invariant derivative and quotient,
including growth of Z despite decrease of F, plus 18 scalar
relaxation prefixes (not physical fields). Independent rational replay,
source binding, deliberate tamper rejection and native CORE
finite SAT/UNSAT with independently verified certificates.
No CDCL fallback or proof-memory promotion. Gate entry for arbitrary
actual solutions, R3 trajectory regularity and universal regularity
remain UNKNOWN. Independent mathematical review required.
