# SPATIAL48 — separate spatial truncation, cutoff and pressure errors

Parent: NONLINEAR-TAYLOR47 PR #193, head 4dc5348e343ccf4d06ed37fe16c525ac02a3bf4b.
Pinned source: run 47082652712, artifacts ns-nonlinear-taylor47-h0001,
-h001 and -h01. This is a research-only candidate-residual audit.
No new schedule, parent edits, main merge, NHC registration or global
regularity claim.

## Initial snapshot decomposition

At t=0 use the archived degree-2 potential P0 and exact derivative
2(P1-P0)/h from h=1/10000. For r=12 preserve both arrays exactly.
For r=8 crop the potential and regenerate the finite Galerkin derivative;
for r=18 generate a new Gaussian-gauge dyadic potential and derivative.
These latter cases are new reference candidates, not nested exact PDE
solutions. Compare unwindowed periodic velocity and the compact
velocity obtained by windowing both potential and derivative:
U=curl_theta(chi A), U_t=curl_theta(chi A_t).
Physical frequency q=2*pi/L, L=16, nu=1/4.

Compute all Fourier coefficients of F=U_t-nu*q^2 Delta_theta U-
q U cross curl_theta U with exact integer convolution, rational
q midpoint and a rigorous norm uncertainty for pi. The raw reference
residual includes a large gradient contribution. On the periodic
box, for each nonzero mode m split its energy into the orthogonal
gradient part |m dot F_m|^2/|m|^2 and the solenoidal complement.
Accumulate integers by frequency shell and round rational sums
outward. Zero mode is retained in the solenoidal part. Split into
max|m_i|<=r and the omitted nonlinear frequencies. This quantifies
the periodic high-mode defect and low-mode defect, not the R3
Leray norm. Differences between windowed and unwindowed diagnostics
do not form an additive decomposition of the true solution error.
For compact candidates replay the whole-space initial overlap with
the exact +8 Gaussian data as in HANDOFF46.

## Compact pressure correction

The previous pressure trial used pr=8, p=4. Select additional
candidate pressure Fourier modes pr=16,24 and windows p=4,6,8
(as permitted by support). A numerical periodic gradient projection
only selects dyadic coefficients for a real scalar; no numerical
projection accuracy is assumed. The compact scalar psi and compact
window chi have vanishing boundary derivatives. The gradients
g=grad_theta(chi psi) and c=grad_theta chi are actual whole-space
gradients of compact scalars divided by q.

With real scalar coefficients alpha,beta, minimize
||F-alpha*g-beta*c||_2^2 using the exact rational 2x2 Gram matrix
and Parseval products. The result is a valid whole-space upper
bound on ||P_R3 F||2 after adding the q uncertainty. This is a
two-dimensional exact fit of each candidate gradient, not a proof
that the compact pressure is the exact whole-space pressure.
Archive dyadic scalar coefficients, window, fitted scale and
constant. Use the best independently valid upper bound. The
constant is a pressure gauge before windowing, but is relevant
after windowing because it produces an extra compact gradient.

For compact F also select a compact solenoidal test V by a
dyadic potential based on the periodic curl inverse of F. It is
exactly divergence-free after compact reconstruction. By duality
||P_R3 F||2 >= |<F,V>|/||V||2; subtract the q uncertainty from
this lower bound. Unlike the periodic projection diagnostic,
this inequality applies on all R3. It need not be sharp.

## Continuous-time extension

For archived TAYLOR47 quadratic slabs h=.001 and .01 retain the
same three dyadic potential controls. Reuse the exact Bernstein
residual kernel; replace only its compact pressure trial by
pr=16,p=4 and pr=24,p=8 with exact Gram fits. All five controls
are bounded, so the maximum is a uniform time-slab upper bound.
Recompute the original nonzero initial overlap, then try the
existing conditional weighted H1 comparison for k=1,2,4. A
successful slab covers only that new reference, not the earlier
archived .1 checkpoint. Any analytic lemma still needs
independent mathematical review; actual global entry is UNKNOWN.

Local floating-point pilot on n=96, L=16, r=12, p=4 at t=0:
periodic projected defect approximately 5.11344; pressure fit
pr=16,p=4 approximately 7.09821; pr=24,p=8 approximately 6.51851.
The earlier pr=8 correction was around 132.79. These are
diagnostic numerical estimates, not certified values. Compare
them with the exact campaign rather than treating them as proof.
CI includes exact Gram arithmetic, periodic projection fixtures,
compact gradient curl identity and six actual audit configurations.
