# GRAND03 — direction coherence and the energy clock

Research only, original unforced 3D incompressible NS on R3. No new
universal theorem is claimed. Classical antecedents: Constantin–Fefferman
(1993), Beirao da Veiga–Berselli (2002), "On the regularizing effect of the
vorticity direction in incompressible viscous flows", Differential and
Integral Equations 15, 345–356.

Let E=||u||_2^2/2, Z=||omega||_2^2/2, P=int omega.S.omega,
D=||grad omega||_2^2. Then E'=-2 nu Z, Z'=P-nu D. On a smooth interval,
let K(t) be the supremum of |sin(angle(omega(x),omega(y)))|/sqrt(|x-y|)
over distinct pairs with |omega(x)|,|omega(y)|>M and |x-y|<=r,
with fixed M,r>0. This supremum is not approximated by a proven upper
bound in this experiment.

Conditional analytic route (review required):
* The symmetrized Biot–Savart strain kernel contracted with two copies of
  omega(x) is bounded by C |omega(x)|^2 |omega(y)| sin(angle)/|x-y|^3.
* For high/high near pairs the angular hypothesis replaces the singular
  kernel by K(t)|x-y|^(-5/2). HLS maps L2 to L3. Interpolation gives
  ||omega||_3^2 <= C ||omega||_2 ||grad omega||_2. Thus this production
  contribution is at most C K(t) ||omega||_2^2 sqrt(D).
* For high/high far pairs, Cauchy–Schwarz bounds the truncated kernel
  by C r^(-3/2)||omega||_2^3 after integrating in x.
* Low targets contribute at most C M ||omega||_2^2 using the L2 strain
  bound. For high targets and low sources, the L3 Calderon–Zygmund bound
  gives C M^(1/3)||omega||_2^(5/3) sqrt(D).
* Young absorption (nu D/2) therefore gives, with finite constants,
  Z' <= C_nu K(t)^2 Z^2 + C_nu M^(2/3) Z^(5/3)
        + C M Z + C r^(-3/2) Z^(3/2).
  Integrating Z'/(1+Z) and using the energy identity on a finite horizon
  shows that uniform finiteness of int K(t)^2 Z(t) dt suffices for
  uniform H1 on the existing smooth prefixes and continuation.
  This is a sufficient conditional route, not a proof of its premise.

Experiment: exact compact C3 divergence-free polynomial data from
ORCH15, with two training shapes and a distinct shape holdout. Rational
axis-aligned pair scans select points in two high-amplitude relative
sample gates. Each accepted witness also satisfies the absolute M=1
and r=1 gates. Fixed-energy scaling u_q(x)=AMP*q^3*u(q^2*x) preserves
angle and gives K_pair^2(q)=q^2 K_pair^2(1), W(q)=q^4 W(1), W=D/(2Z).
The finite catalog compares K^4 <= B W^p for p=0,1,2 with B frozen
from training and four multipliers. A violating pair refutes a proposed
upper bound; no observed violation means UNKNOWN outside the finite
catalog. For p=0 any nonparallel high pair under concentration excludes
a finite coefficient depending only on E (subject to smoothing review).
p=1 is scale-matched but by itself only bounds the clock by a constant
times int sqrt(D Z) dt; the energy identity does not control that integral.
p=2 is even less useful for continuation. No proof promotion or CDCL.
