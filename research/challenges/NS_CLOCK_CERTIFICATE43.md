# CLOCK-CERTIFICATE43 — actual whole-space reconstructions and a posteriori bound attempt

Dependency: ENTRY42 PR #188, head 21c54a1e34f7f208dc68f34e7d5111b3b6424aae.
Inputs: ENTRY42 run 47058569695, artifacts ns-entry42-n80-L12 and
ns-entry42-n96-L16. They supply periodic candidate modes at the first
sample below the threshold and at t=3.0; they do not supply a certified
R3 trajectory. The exact initial field is the +8 Gaussian-potential
CLOCK38 profile, nu=1/4.

## Compact, exactly solenoidal candidate

Let theta=2*pi*x/L and use the Fourier Coulomb potential of a retained
periodic velocity, quantized to dyadic rational real and imaginary
coefficients with exact conjugate symmetry. The quantization defines
a candidate; it is not an interval enclosing the exact solution.
Set

    f(theta) = (1-sin(theta/2)^(2p))^3
    chi(theta) = f(theta_1)*f(theta_2)*f(theta_3)
    U = curl_theta(chi*A) on [-L/2,L/2]^3, zero outside.

The polynomial f and its first five derivatives vanish at both faces.
The potential extends as C^5, so U extends as C^4 with distributional
divergence exactly zero. The physical gradient is (2*pi/L)*grad_theta.
Since sin(theta/2)^2=(2-z-z^-1)/4, all window coefficients are rational.
Exact integer separable convolution gives U's trigonometric
coefficients; no floating FFT is used in their subsequent norm audit.
Replay the Fourier divergence, reality, and curl Parseval identities.

For coefficient sums s0=sum |U_m|^2, s1=sum |m|^2 |U_m|^2,
s2=sum |m|^4 |U_m|^2, the whole-space norms satisfy

    ||U||2^2 = L^3*s0
    ||curl_x U||2^2 = L^3*(2*pi/L)^2*s1
    ||Delta_x U||2^2 = L^3*(2*pi/L)^4*s2
    E_U*Z_U/K_nu = 27*L^4*s0*s1/(2^22*nu^4).

The last ratio is exact rational: pi cancels. Outward rational sqrt
bounds and the verified Machin pi interval also give the equal L2
and curl-error allowance at an endpoint, by the strict CLOCK38 gate.
A compact candidate below the gate is NOT a certificate that the
true solution reached it. Measure the H1 distortion due to the window
relative to the retained quantized periodic field; do not identify
this with solution error or choose a zero field as a proof.

## Continuous time and whole-space residual

Construct a continuous piecewise affine solenoidal field U(t), starting
at the exact Gaussian u0, then interpolating the compact checkpoints.
For this approximation, r=U_t+P_Leray((U.grad)U)-nu*Delta U is a
whole-space residual, not the periodic RK defect. The projection is
L2 contractive. On every complete time slab, convexity gives bounds
for U's spatial norms, and U_t is constant. For compact-to-compact
slabs use the exact Fourier coefficient difference together with
diffusion, bounding the L2 norm of U_t-nu*Delta U at the four corners
of (time, physical frequency squared interval). Then

    R >= ||r||2 via ||U_t-nu*Delta U||2 + ||U||inf*||curl U||2
    M >= ||U||inf + ||grad U||inf.

For the initial Gaussian-to-compact slab, use the triangle estimate
for the linear terms and analytic Gaussian derivative bounds. The
initial H1 error is exactly zero because U(0)=u0. The Gaussian norm
bounds use the Fourier transform, Gaussian moments, and the exact
CLOCK-EXPOSURE41 initial moment weights. An independent stationary
reference U=u0 yields an explicit short local prefix as a sanity check.

Use the conditional H1 lemma in NS_CLOCK_ENTRY42.md to propagate
y=||u-U||H1^2 with rational time subdivisions and outward rounding.
A step is accepted only with a strict upper bound below
(5*nu/2)^2. The residual bound is for the constructed approximation,
not an assertion that it is small. If the bound cannot continue,
stop the proof ledger at its last accepted time and leave actual
entry UNKNOWN; a failed sufficient estimate is not blowup.

## Experiments

1. Replay both archived crossing/final snapshots, on 80^3/L=12 and
   96^3/L=16, with two cutoff widths on the larger box. Compute exact
   candidate norms, error allowances and a conservative affine-path
   residual audit. Two snapshots are not dense enough for a credible
   tight time-residual estimate.
2. Rerun the same ENTRY42 numerical method on 64^3/L=16, instrumented
   only to save all 30 positive-time checkpoints at spacing 0.1.
   Reconstruct and audit the continuous piecewise affine R3 candidate.
   Retain these coefficients for subsequent tighter residual work.

This first proof attempt deliberately uses conservative Fourier L1
supremum bounds, triangle estimates at the initial transition, and
a piecewise affine time interpolant. These may be far too pessimistic.
There is no claim of a validated global solution until the entire
smooth prefix and strict endpoint have both been certified and the
analytic lemma independently reviewed. A passing CI job alone only
means that the reconstruction and audit ran correctly. Universal
regularity and NHC proof promotion remain UNKNOWN/false.
No modification to either parent PR, no new schedule and no merge
into main without review.
