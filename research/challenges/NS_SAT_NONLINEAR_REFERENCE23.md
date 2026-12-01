# ORCH23 — nonlinear Picard/Duhamel reference with full error budget (R3)

Source: ORCH22 #150, dedicated CI 2/2 at 7966ca8099be6c068ef66baefcf5799291519a98.
Unforced incompressible R3, viscosity 1, same unchanged thirteen descriptors.
This is a finite nonlinear reference construction, not a heat-only inference
about actual vortex rotation. No pointwise orientation observations or claims
of global coverage. No T3 transfer.

## Finite exact nonlinear reference

Use the convolution-normalized X_j norms and symmetrized projected bilinear
operator B from ORCH21/22. Let v_0 be the heat reference and, on a stage
starting at s, let

    v_(n+1)(t) = v_0(t) - integral_s^t exp((t-r) Delta) B(v_n,v_n)(r) dr.

This includes all output frequencies and uses the actual bilinear operator,
not numerical samples. For n>=0 let R_n=(d_t-Delta)v_n+B(v_n,v_n).
The difference h=v_(n+1)-v_n has zero initial value and solves
(d_t-Delta)h=-R_n; R_(n+1)=2B_sym(v_n,h)+B(h,h).
For F_n>=integral X_-1(R_n), J_n>=integral X_0(v_n)^2, and
V_n>=integral X_1(v_n), let X=X_-1(h), Y=X_1(h), r=X_-1(R_n).
Heat comparison X'+Y<=r gives both sup X<=F_n and integral Y<=F_n.
Furthermore multiplying by X and using X(t)<=integral_s^t r yields

    integral X_0(h)^2 <= integral X Y <= integral X r <= F_n^2/2.

Thus with q>=sqrt(J_n/2) (exact outward rational square root),

    C=F_n q,
    J_(n+1)<=J_n+2C+F_n^2/2,
    F_(n+1)<=C+F_n^2/4,
    V_(n+1)<=V_n+F_n.

These are recursive upper bounds, not evaluated fields or assumptions of
convergence. The residual identity and symmetrized half-bound account
for every cross and self interaction. Use finite orders 0,1,2 only.
Carry the complete cumulative correction cap sum F_k. If a candidate
worsens, retain the original heat option. The inherited analytic premises
need independent review. The strict ORCH22 comparison applies to each
new reference on the stage, with all-time or finite-time bounds.

## No reset at a reference handoff

For the corrected first stage, the true error satisfies the same
strict bootstrap as ORCH22 with its updated F,J,V. At T, when changing
to a subset of the original-time heat atoms, charge all removed nonlinear
corrections, all removed heat mass, and the complete outgoing error:

    epsilon_next = Xstar_previous + dropped_heat_cap + sum F_k.

The second stage extends to infinity under the same positive dissipation
criterion. The full clock sums both reference and error contributions.
No omitted tails, no restart of the true solution, no reset of time.

## Actual vorticity relation (conditional, not measured orientation)

On a certified stage, u=v_n+w and curl u-curl v_n=curl w exactly.
Therefore the integral of the spatial sup norm of that difference is
bounded by integral X_1(w), via Fourier inversion. This controls the
integrated vorticity error relative to a genuine nonlinear Picard reference.
It does NOT bound pointwise unit vorticity direction in regions where
vorticity can vanish, or certify material rotation, angular alignment,
or a uniform arbitrary-data nonlocal strain estimate. Those remain open.

## Regression and communication

Replay the identical ORCH22 catalog as order zero, compare every admission
and clock exactly; run finite nonlinear orders 1 and 2, separately compare
admission, optimal clock and successful handoffs. Original unresolved
descriptors remain unchanged. No expectation of new admissions is encoded.
Check rational square-root certificates by exact outward/minimal grid
inequalities. Reject omitted correction, corrupted residual, altered
difference budget, foreign domain, altered start time, omitted handoff mass
and changed carried error. Native CORE chooses and proves finite optimality;
all CNF/certificates and independent audit outputs bound to source.
Scoped affine proof graph replays gradient/curl error/enstrophy caps and
full handoff, with UNKNOWN when required premises are removed.
Arithmetic and Boolean replay are not a formal proof of the analytic
PDE premises. No registered NHC theorem certificate, no CDCL fallback,
no direct main merge or additional schedule; universal regularity UNKNOWN.
