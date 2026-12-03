# RESIDUAL44 — signed whole-space residual of compact affine candidates

Parent: CERTIFICATE43 PR #189, exact head 75cdb40adce4f78d31c3f145181c16f0e82c0ffd.
Source archive: run 47067801461, artifact ns-cert43-trajectory-n64-L16,
artifact id 15700950641. Its 30 dyadic potentials define compact solenoidal
fields, NOT a certified trajectory of the original Gaussian +8 R3 solution.

## Initial analytic improvement

From CLOCK38's stated inequality Z' <= 2 nu Z^3/K_nu and its rational
initial moments, Z(t) <= Z0/sqrt(1-4 nu Z0^2 t/K_nu) before the denominator
vanishes. A rational upper bound on Z0 and lower bound on K give a strict
lower bound on the possible maximal smooth time, using H1 continuation.
This improves the previous very pessimistic local prefix without proving
any of the missing time interval. The bound is conditional on the
analytic CLOCK38 inequality and its continuation argument; no novelty claim.

## Preserve cancellations before taking norms

For each compact-to-compact pair a,b separated by h, define the
whole-space solenoidal candidate U=(1-s)a+s b, s in [0,1].
Use dimensionless theta, q=2*pi/L. The physical projected residual is
P_R3[U_t - nu q^2 Delta_theta U - q U cross curl_theta U].
The omitted kinetic-energy gradient is killed by the Leray projection.
Each of the three degree-2 Bernstein controls has the same U_t=(b-a)/h,
linear diffusion controls at a,(a+b)/2,b, and nonlinear controls
a cross curl(a), (a cross curl(b)+b cross curl(a))/2, b cross curl(b).
A norm bound on all three controls bounds the whole interval by convexity
and the nonnegative Bernstein weights summing to one.

Compute the signed Fourier products exactly by Kronecker encoding of
three-dimensional integer polynomials and GMP arbitrary precision
multiplication. Pad to side 2*n-1 in each coordinate, use a balanced
digit base strictly more than twice the explicit convolution coefficient
bound, and decode signed coefficients including borrows. No FFT numerical
error enters this convolution. Replay independent small exact direct
products and the signed midpoint control. Keep exact dyadic/window
denominators; compute the sum of the signed residual coefficients before
taking the Parseval norm. Enclose q in the existing rational pi interval.
Bound the q and q^2 uncertainties via triangle inequalities for the
nonlinear and diffusion controls. The compact fields and their derivatives
vanish sufficiently at the faces for these whole-space norm identities.

## Compact gradient cancellation

For each residual control, choose a real scalar psi from an approximate
low-frequency periodic pressure projection, quantize to dyadic rational
coefficients and multiply by the same C^5 compact window. The choice is
heuristic but the subtraction is exact: grad_theta psi is the physical
gradient of the compact scalar psi/q. The R3 Leray projector annihilates
that gradient, so ||P_R3 residual||2 is bounded by the norm after gradient
subtraction. The scalar is not claimed to be the exact R3 pressure.
Either the raw or the gradient-corrected bound is valid; take their minimum
per Bernstein control, and compare the entire-slab maximum with the old
CERT43 bound. This is a genuine bound on the residual of the specified
candidate, not an upper bound on true solution error by itself.

## Test design and scope

Re-use three pairs of original archived potentials (full r=12, p=4, L=16):
t=.1-.2 (early), 1.0-1.1 (middle), 2.9-3.0 (late). Archive exact
Bernstein control norm bounds, source hashes and the old/new ratio.
A hypothetical H1 propagation with zero initial error measures the
capacity of the new bound; it is NOT evidence that the actual solution
has zero error at that slab start. The initial Gaussian-to-compact
transition and the rest of the trajectory are explicitly unresolved.
No claim of a continuous-in-time certificate or global regularity for
the strong profile, no NHC promotion or new schedule. A negative outcome
is a valid research result. CI success means the exact arithmetic ran.
