# NS-GLOBAL-SYSTEM-03 — exact a posteriori whole-system proof gate

Purpose: bridge the gap between numerical peak/decay in NS-GLOBAL-SYSTEM-02 and a mathematically sufficient continuation certificate for the unchanged four-mode stress datum. Work on the volume-normalized unforced incompressible 2pi-periodic torus with viscosity 1. Universal periodic and R3 regularity remain open.

## Error tube

Let U(t) be a continuous, piecewise cubic-in-time, finite Fourier reference with rational coefficients, real, mean-zero and divergence-free. It is not assumed to solve NS. Define the full residual R=U_t+P(U.grad U)-Delta U, where P is the Leray projector, and v=u-U. Set X=||grad v||_2 and Y=||Delta v||_2. Both u and U are mean-zero, so ||v||_2<=X. The exact Fourier embedding gives ||v||_infty<=B Y, with B<5: sum_{k!=0}|k|^-4 is bounded by the cube |k|_infty<=8 and the tail 24/8+2/(3*8^3), strictly below 25.

Pair the error equation with -Delta v. In U.grad v, the transport integral cancels by div U=0, leaving at most ||grad U||_infty,F X^2. In v.grad U, integration by parts gives at most (||grad U||_infty,F+||Hess U||_infty,F) X^2. The self term is bounded by B X Y^2. Residual contributes <=||grad R||_2 X. Thus

X X' + (1-B X)Y^2 <= G X^2 + ||grad R||_2 X,
G=2||grad U||_infty,F+||Hess U||_infty,F.

When X<=1/10, the dissipation reserve exceeds 1/2. Drop this favorable term and regularize the norm at zero. On an interval of length h, let g>=int G and m>=int ||grad R||_2. If g<1, the bound X(t)<=(x+m) exp(g)<=(x+m)/(1-g) holds up to the first possible cap crossing, starting with X<=x. Round upward; strict bound below 1/10 closes the interval by continuity and H1 continuation. The endpoint upper bound feeds the next interval. Reference continuity and exact initial matching are checked. A failed cap says nothing about actual blow-up.

If at a certified endpoint ||grad U||_2+X<1/5, then full u has ||grad u||_2<1/5. The same energy argument with U=0, R=0 shows its H1 norm cannot increase and gives global continuation for this datum. This small H1 condition also applies directly to small initial controls. No finite-dimensional stability assertion is substituted for the PDE.

## Exact computation

Floating-point FFT/RK4 proposes reference endpoint and slope coefficients only. Quantize to integers with common denominator 2^40, enforce k.c=0 and opposite partners exactly. Cubic Hermite interpolation gives continuous reference segments. Compute nonlinear convolution of all polynomial Fourier coefficients in C++ signed int128, with a checked total l1 integer envelope and explicit overflow bounds. Include every output wavevector up to twice the reference cube; the reference residual vanishes outside. Leray projection denominators are exact positive integers |k|^2. Round absolute projected coefficients upward and sum squared H1 terms using arbitrary precision integers. Python integer square roots give outward norm bounds, and integration of monomials and the Gronwall bound use exact fractions. No FFT roundoff is trusted in the proof. Coefficient arrays and per-interval proof arithmetic are retained and can be replayed with --replay and the same input parameters.

Constant-reference and malformed-divergence controls cross-check the residual helper against NS-GLOBAL-SYSTEM-02 exact rational differential and analytic shear. Independent review of the analytic inequality and code is still required; this is not a new registered NHC certificate. Numerical path generation or passing CI alone cannot prove global regularity.

## Scope

First objective: close the original stress datum past the prior 23/1024 horizon, then reach its observed peak and subsequent small H1 tail if possible. Report the last closed time, cap failure, and residual mass separately. If not achieved, use the residual/linear-growth decomposition to choose the next method. General theorem requires an a priori bound uniform over arbitrary smooth initial data, not just successful validation of this trajectory.
