# MINIMAL08 — energy-clock geometric budget and conditional continuation
13.12.2026. R3 OPEN. Analytic extension of MINIMAL06 renewal/no-return and MINIMAL07 signed memory. No numerical or universal regularity claim. All identities below are for smooth prefixes of unforced incompressible NS on R3, fixed K>0, unitary Fourier transform.

Definitions: E=||u||2²/2, Z=||curl u||2²/2, w=high-pass u, Z_H=||curl w||2²/2, Q_H=||grad curl w||2², Z_L=Z-Z_H<=K²E. P=P_HHH=-4 int det S_H, C=4 int |det S_H|, gamma=P/C (zero when C=0). Exact Z_H'=P-nu Q_H+J_H. The established absolute renewal estimate is |J_H|<=A K^(5/2) sqrt(2E) Z, A=6/(pi sqrt(10))+2 C_S/(pi sqrt(14))^(1/3), with a valid vector/tensor homogeneous Sobolev constant C_S.

## Geometric Riccati inequality
Trace-free determinant and interpolation: C <= b Z_H^(3/4) Q_H^(3/4), b=4 C_S^(3/2)/(3 sqrt(6) 2^(3/4)). Thus P<=b gamma_+ Z_H^(3/4) Q_H^(3/4).
For x>=0 and d>=0, max_x(d x^(3/4)-nu x)=27 d^4/(256 nu³), by elementary differentiation (including d=0). Consequently
P-nu Q_H <= a_nu gamma_+^4 Z_H³, a_nu=C_S^6/(864 nu³).
Optionally reserve eta nu Q_H, eta in (0,1), by replacing nu by (1-eta)nu in a_nu; this gives a dissipative inequality but a larger coefficient.

## Depleting renewal allowance and energy clock
Define B(t)=sqrt(2) A K^(5/2) E(t)^(3/2)/(3nu), Y(t)=Z_H(t)+B(t). Since E'=-2nu Z, B'=-A K^(5/2) sqrt(2E) Z <= -|J_H|. Therefore
Y' <= a_nu gamma_+^4 Z_H³ <= a_nu gamma_+^4 Z Y².
For nonzero solution Y>0; the zero-energy case is trivial. On all smooth prefixes,
1/Y(t) >= 1/Y(a) - a_nu int_a^t gamma_+^4 Z ds.
Define D_gamma(a,t)=int_a^t gamma_+^4 Z ds = (1/(2nu)) int_a^t gamma_+^4 (-E') ds. This is a geometric cost measured against dissipated kinetic energy, not a time average or the cube-production-weighted mean gamma.
If for a fixed a,K a uniform a priori bound D_gamma(a,t)<=D_*<1/(a_nu Y(a)) holds on all smooth prefixes before an endpoint, then Y(t)<=Y(a)/(1-a_nu Y(a)D_*), Z_L<=K²E(a), and standard H1 continuation excludes finite-time loss of regularity. In particular a sufficient unconditional-on-gamma small-data gate is a_nu Y(a) E(a)/(2nu)<1 since gamma_+<=1. If gamma_+<=g is independently proved, D_*<=g^4 E(a)/(2nu); the sampled maximum is not such proof. Conversely, if a finite first singular time occurs, every fixed a,K must have lim_{t->T*} D_gamma(a,t)>=1/(a_nu Y(a)), by the continuation implication. This is a necessary cost, not a contradiction.
D_gamma is finite by energy, but finiteness alone is insufficient: the strict threshold matters. The renewal allowance grows as K^(5/2), and no theorem forces a suitable entry a,K. This is a sufficient conditional bound, no novelty claim or proof of arbitrary-data regularity.

## Numerical audit and next test
MINIMAL07 run 49148990371: at check, 32³ reverse seed -8125 nu=.002 T=7 completed, three 48³ jobs still running. No new simulation performed here. Prior logged capacity-weighted signed gamma means at K=2,4,6,8 (.21151195,.14601395,.07272328,.02738784) do NOT determine D_gamma, which weights positive gamma^4 by total Z. Need raw trace: for each K compute trapezoidal D_gamma, verify energy-clock quadrature and initial Y, compare margins under valid domain-specific Sobolev/renewal constants; report actual signs and spatial/time refinement. Periodic constants cannot certify R3. No interval certificate. Main PDF unchanged. The reported 97.26% at K8 is 1-net/absolute production over sampled T=7, not percentage of positive production itself and not a universal bound.
