# NS R3 VORTEX-LOCK09 — two structural thresholds and exact dynamic radial feedback

Research-only successor to LOCK08 #240 at 5fec7cbc64f5a1e7dfbdc6881148bd9359576a57. Its audit run 47498821107 passed. No universal theorem or literature novelty claimed. Unforced incompressible R3, positive fixed viscosity, normalized pressure, smooth decaying solution prefix; fixed spatial center translated to zero.

## Parameter family and exact thresholds
Take v_k=(-y,x,0)(1-r^2)_+^4 (z+k z^5), k>=0, in the nondimensional initial-state coordinates of LOCK08. These are compact C3 prototypes, not time histories, with zero radial velocity and zero rigid-rotation projection. The pressure and kinetic energy depend quadratically on k, so F'(0)/pi is a quartic polynomial exactly. Compute it from five exact rational evaluations; additional four evaluations verify the reconstruction. A separate direct method reconstructs interior pressure polynomials and the matched exterior harmonic tail, integrates the entire product of head and radial acceleration, and matches at k=0,20,100,220. No approximate quadrature is used.
The descending coefficients are
-268752575863101073/6484675415472363609747860988375,
2672899740347669192/425822963492556709833349220625,
5647021739714178181/10407414987727042306802405625,
2110450090461224/286208920818607989076875,
-57552811307/288286950817490625.
The exact simple positive roots lie in (768287/59198,960508/74009) and (12750153/59153,8447006/39189). Numerically 12.97825940077 and 215.54533159794. The initial hypothesis of a unique positive root was rejected: the leading coefficient is negative, two sign changes in descending coefficients give at most two positive roots by Descartes, and the two exact sign brackets establish exactly two. F'<0 below the first, F'>0 between, F'<0 above the second. A smooth radial cutoff approximation as in LOCK08 preserves all coefficient signs for sufficiently close approximation (continuity of the polynomial coefficients follows from continuity at five distinct k). The signs at k=0,20,300 persist, giving exactly two positive roots for sufficiently close smooth profiles, approaching the prototype roots. No explicit smoothing tolerance is certified.

Even at a neutral root, the initial radial acceleration cannot vanish identically: at a sphere-tangent state q_t=2e/r-p_r. If this vanished everywhere, p_r=2e/r>=0. Along the axis of rotation e=0, and normalized p(infinity)=0 forces p(0)=0. Along any ray with nonzero velocity somewhere, integrating p_r gives p(0)<0, a contradiction to continuity. Thus F=F'=0 does not make radial-free motion an invariant set. This statement also holds for the smooth approximants. The parameter k is not an evolving variable of NS; no evidence here of a forced crossing of the second threshold during any trajectory.

## General signed identity without radial-free assumption
Let q=u_r=n.u, e=|u|^2/2, B=p+e, b=B-bar(B), dmu=r^-2 dx=dr dOmega. Bar denotes sphere mean. Put A_e=int (e-bar(e))^2/r dmu and C_e=int (p-bar(p)) [partial_r(e-bar(e))+2(e-bar(e))/r] dmu. Then F=-int b q dmu. On each sphere int q dOmega=0. The radial momentum and head equations read
 q_t+u.grad q=(2e-q^2)/r-p_r+nu n.Delta u,
 B_t+u.grad B=nu Delta B+p_t-nu|omega|^2.
Using the product rule, weighted transport integration by parts and the cancellation of int b b_r dr dOmega, one obtains the exact full-field identity
 F'=-2 A_e-C_e
    +int [(3b/r+bar(B)_r)q^2-q(p_t-nu|omega|^2)] dmu
    -nu int [q Delta B+b n.Delta u] dmu.
The term involving p_t is actual normalized pressure variation, not independently prescribed forcing. In the first integral p_t can be replaced by its angular fluctuation, since q has zero sphere mean. On a sphere-tangent state q=0 and n.Delta u=0, recovering LOCK08. No angular mode is dropped.

The viscous pairing has an exact adjoint version:
 int [q Delta B+b n.Delta u] dmu
 =2 int q L_b b dmu-4pi u(0).grad B(0),
 L_b b=b_rr-b_r/r+(Delta_S b+3b)/r^2.
Indeed n.Delta u=q_rr+4q_r/r+(Delta_S q+2q)/r^2 by incompressibility. Integration by parts in dr and dOmega yields the boundary expression [b q_r-b_r q+4bq/r]_0^infinity. At zero b=r grad B(0).n+O(r^2), q=u(0).n+O(r); hence the lower endpoint contributes -4pi u(0).grad B(0). The apparent singularity in L_b cancels on the first-order angular term, so it is locally bounded. The center term cannot be dropped for general flows. These identities require decay and sufficient differentiability to justify the integrations and their time differentiation. Direct formula and adjoint formula are equivalent under these hypotheses.

Thus the exact additional dynamic radial feedback is
 R_dyn=int [(3b/r+bar(B)_r)q^2-q(p_t-nu|omega|^2+2nu L_b b)]dmu+4pi nu u(0).grad B(0).
 F'=-2 A_e-C_e+R_dyn.
Unlike the absolute comparison remainder of LOCK06 this is a signed exact expression. It exposes the temporal pressure, radial transport and center contribution rather than assuming a sign or throwing away deformation. It does not by itself give a priori control; in particular p_t, L_b b, and the center term need genuine bounds.

## Conditional bridge and next obstruction
Fix t0<T and a candidate center. If
 (1/nu^2) int_t0^T (T-t) [R_dyn-2 A_e-C_e]_+ dt <infinity,
 then integrate F' and its positive part using Tonelli to bound int F_+ dt, and the Newton weighted energy law in LOCK03 gives finite int D dt. Under the suitability and fixed-center hypotheses in LOCK06, the one-point gradient epsilon criterion then gives local regularity. This is a sufficient criterion only, equivalent here to a weighted positive F' budget, not an unconditional new global estimate. Need control from the PDE, uniform coverage of possible singular centers and appropriate treatment of spatial escape. Two roots in a one-parameter family do not establish a time-dependent restoring law or exclude other mechanisms.
Next: derive an actual a priori bound on the signed radial-pressure feedback using pressure dynamics or find a genuine obstruction; explicitly keep the center term and retain both sign regimes as regression controls. Do not equate root isolation with an NS evolution or native SAT proof.

## Executed evidence
Local Python run completed successfully after correcting the initial one-positive-root hypothesis: 9 exact parameter evaluations (5 interpolation and 4 replay), 4 separate direct pressure reconstruction comparisons with boundary matching, 2 isolated positive roots with sign brackets and Descartes check, symbolic general flux algebra and radial adjoint, 6 exact integrated adjoint fixtures. SHA256 be8252ae8e9cd24b8a1d8582e9ef53baba3e17a3ee0bb1da4b00bfbfdf65fd33; Git blob bb755254f7996703ba02905e618e3959b5c562b1. Reproduce python research/challenges/ns_r3_vortex_lock09.py. No PDE trajectory, native CORE decision or independent theorem audit. PR-only reproducibility CI; main, active registry, scheduled orchestrator and prior certificates unchanged. Universal regularity UNKNOWN.
