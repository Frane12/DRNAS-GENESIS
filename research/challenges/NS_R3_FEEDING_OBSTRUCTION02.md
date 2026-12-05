# R3 FEEDING-OBSTRUCTION02 — an exact inward mechanical feeding witness

Proof obligation #153 (vortex lifecycle), related #209 RADIAL-FEED01 exact source 49c67c495ef5513c99ea5b531d91a2d2319574fb, dedicated run 47229928548 and common run 47229928582 successful; #209 remains an unreviewed draft. The adapter is self-contained on confirmed main 41e3c908d4a8e7214ace1845c8f13dc2b1ceb2e8. No changed PDE, no periodization, no omitted pressure tail. This is an analytic initial-field obstruction, not a time-evolution experiment, no native new decision. Independent mathematical review pending.

## Exact field and pressure

Use standard unnormalized spatial integrals, kinematic pressure decaying at infinity, unforced incompressible NS at fixed viscosity nu>0. Let X=(x,y,z), R=|X|, S=diag(1,1,-2) and

  u(X)=exp(-R^2/2) (x(1-z^2), y(1-z^2), z(x^2+y^2-2)).

This is the pure-strain specialization of the Gaussian solenoidal family in #209. Direct differentiation gives div u=0, grad u(0)=S. The field is real odd Schwartz and has positive finite energy E0 (indeed 7 pi^(3/2)/8 from the Gaussian moments). For q=tr((grad u)^2), p=N*q, N=1/(4 pi |X|), solves -Delta p=q on all R3. Pressure is even, smooth; no free external pressure. Put H=Hess p(0). The distributional Hessian of N is PV[(3nn^T-I)/(4 pi R^3)]-I delta_0/3. Contraction with trace-free S removes the delta term and constant angular moment. Thus

  tr(S H)=3 int_0^infty mean_{n in S^2}[(n^T S n) q(R n)] dR/R.

This integral converges at both endpoints: the mean vanishes quadratically near zero and decays with the Gaussian at infinity. For mu=n_z, write q(Rn)=exp(-R^2) Q(R,mu). Direct polynomial differentiation yields

  Q=-2 mu^4 R^6+20 mu^4 R^4+2 mu^2 R^6-16 mu^2 R^4
      -6 mu^2 R^2+2 R^4-6 R^2+6.
  mean[(1-3 mu^2)Q]= (8/5)R^2-(32/105)R^4-(8/105)R^6.

Using int_0^infty exp(-R^2) R^(2j-1) dR=(j-1)!/2 for j>=1 gives exactly tr(S H)=12/7.

## Full mechanical flux sign

At the fixed center 0 define K(r)=int_{B_r}|u|^2/2 and F(r)=int_{partial B_r}(p+|u|^2/2) u.n, positive outward. Since div u=0, any spatially constant pressure cancels exactly. As r->0, u(rn)=r Sn+O(r^3), and p(rn)-p(0)=r^2 n^T H n/2+O(r^4) by evenness and smoothness. Isotropic spherical fourth moments give

  K/(4 pi r^5) -> tr(S^2)/30=1/5,
  F/(4 pi r^5) -> [tr(S^3)+tr(S H)]/15=(-6+12/7)/15=-2/7,
  -F/K -> 10/7.

Therefore there exists a positive r_* with F(r_*)<0 and K(r_*)>0. This limit is not a flux estimated by neglecting pressure: the exact full Newton pressure contributes 12/7 to the cubic moment. The sign reversal u->-u preserves energy and pressure but reverses F, so no universal outward sign follows from the equations' initial-data constraints. Each such Schwartz solenoidal field is admissible initial data for a local smooth NS solution at any fixed positive viscosity; continuity implies the inward sign at a chosen fixed sphere persists for a possibly data-dependent short interval. No assertion about its duration or a singular solution.

## Fixed-energy concentration and the energy-clock obstruction

For b>=1 set u_b(X)=b^(3/2) u(bX) (a family of INITIAL fields at fixed viscosity, not NS space-time scaling). The decaying pressure scales p_b(X)=b^3 p(bX). Direct changes of variables give E_b=E0, K_b(r_*/b)=K(r_*), F_b(r_*/b)=b^(5/2) F(r_*), Z_b=b^2 Z0 for Z=||curl u||2^2/2. Let gamma>0 and r0>0 be fixed and

  a_b(0)=sup_{0<r<=r0} [-F_b(r)]_+/(K_b(r)+gamma r^3)

as in #209. For all sufficiently large b, r_*/b<=r0, so
  a_b(0) >= b^(5/2) [-F(r_*)]/[K(r_*)+gamma r_*^3/b^3].
The lower bound diverges at fixed E0, nu, r0, gamma. More strongly a_b(0)/Z_b >= c b^(1/2) for some fixed c>0. This refutes every universal instantaneous estimate a(t)<=A(E0,nu,r0,gamma) Z(t) with finite A across all such initial fields. The same scaling refutes bounds A Z^p with p<5/4. It does NOT refute A depending on full initial data, a signed-in-time cancellation law, a bound on the actual time integral of a, or a more selective feeding functional. At p=5/4 scaling alone is inconclusive; the global energy identity only controls integral Z, not automatically integral Z^(5/4). A smaller radius or finite energy alone therefore cannot close the #209 scalar feeding criterion. No claim that all vortex lifecycles have persistent inward flux.

## Replay and next proof obligation

Two separate exact arithmetic formulations (Cartesian sparse polynomial differentiation and axisymmetric polynomial integration), with an additional local SymPy derivation, agree on the angular moment, pressure contraction and flux limit. Python Fraction regression: 8 exact fixed-energy scaling fixtures and 8 rejected scope/value tamper controls. Tested source SHA256 0de05480e1fbd77c466880f84aa0a77ee8b457aac6932dcb6a7ec1af147a1837; Git blob 47724645fe5f3a9d62e8577e2db59bda2fe4d487, worker commit 2447317137787ef1ae1175e3fd2e537a8f77ec94. These verify arithmetic in the analytic derivation, not independent review of its premises.

No actual solution trajectory, full time-dependent residual or slab handoff is claimed or applicable to this instantaneous obstruction; the Poisson pressure is evaluated on the complete spatial field. No finite CNF was submitted; native_new_decision=NOT_RUN, universal_regularity=UNKNOWN. Proposed registry record is deliberately inactive until #209 and this proof are reviewed and integrated; use the existing ns-sat-orchestrator plan/execute gate (native CORE audited selection, exact worker pin, independent certificate and artifact hashes). Do not dispatch a standalone experiment or add a new schedule. An actual proof replay adapter must bind the mathematical claim and its reviewed domain; scheduler SAT alone cannot certify this lemma. The next open obligation is a time-integrated local feeding/dissipation bound from full initial data and the coupled pressure/velocity PDE, rather than a universal instantaneous energy-only clock cap.
