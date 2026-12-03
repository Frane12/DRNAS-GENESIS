# NONLINEAR-TAYLOR47 — first nonlinear compact reference and exact time residual

Parent: HANDOFF46 PR #192, head 4906234569822eaf6e2926c43fe3cea9cd129502.
Use the exact Gaussian-gauge initial potential and corresponding overlap
receipt from HANDOFF46 run 47075354575, artifact ns-handoff46-forward.
Verify source SHA256 and independently replay the initial error bounds.
The actual initial error is not set to zero.

## Construction

Let A0 be the dyadic potential selected by HANDOFF46. On its unwindowed
finite periodic velocity V=curl_theta A0 compute the Galerkin vector field

    F(V) = q P_r(V cross curl_theta V) + nu q^2 Delta_theta V,
    F'(V) F(V) = q P_r(F(V) cross curl_theta V
                             + V cross curl_theta F(V))
                         + nu q^2 Delta_theta F(V),

where q=2*pi/L, L=16, r=12 and P_r is the periodic solenoidal Fourier
projection and frequency cutoff (zero mean). Compute a first and second
potential derivative using the Coulomb inverse curl on nonzero modes.
Retain the original gauge of A0. The proposed Bernstein degree-2
potential controls on s=t/h in [0,1] are

    P0=A0, P1=A0+h*A'_0/2, P2=A0+h*A'_0+h^2*A''_0/2.

Quantize P1 and P2 to the same dyadic denominator. The floating
Galerkin derivatives and finite differences only select candidate
coefficients; they are not rigorous R3 solution derivatives.
The exact R3 reference is obtained by the same compact C^5 window
and curl as CERT43 applied to the three controls. It is solenoidal,
C^4 in space and polynomial in time, with finite energy. Compare
against the affine path with controls P0,P2. Both references have
identical initial and terminal fields and the same initial error.
The new terminal field is NOT the old archived t=.1 reference.

## Exact residual on the entire time slab

For a degree-d Bernstein velocity U(s), d=1 or 2, the rotational
unprojected expression U_t-nu*q^2*Delta_theta U-q*U cross curl_theta U
has degree <=2d. Elevate the derivative and linear diffusion to
degree 2d and compute the nonlinear Bernstein product controls:

    B_k = sum_{i+j=k} choose(d,i) choose(d,j)
                U_i cross curl_theta U_j / choose(2d,k).

The derivative controls before elevation are d*(U_(i+1)-U_i)/h.
Compute integer Fourier convolutions via the signed balanced-radix
method from RESIDUAL44, with explicit coefficient bounds; use the
symmetrized mixed products and reuse endpoint products across paths.
Combine signed linear and nonlinear terms BEFORE computing Parseval
norms. Use rational pi enclosures for q and q^2. The residual bound
also permits exact subtraction of a compact scalar gradient per
Bernstein control (Leray annihilates each gradient). Convexity and
nonnegative Bernstein weights give a uniform bound over all s.
Report raw and gradient-corrected upper bounds for each control.
A lower upper bound is not by itself a measurement of the actual
PDE solution error.

## First error propagation (not a reset)

Use STABILITY45 continuum signed strain, gradient and Hessian bounds
on each exact compact velocity control; take maxima using convexity.
For k=1,2,4, initialize the weighted H1 error with the actual
HANDOFF46 Gaussian overlap upper bounds. Test the rational scalar
comparison y' <= A*y+B+C*y^3 on the whole candidate interval.
Report accepted endpoint error caps or insufficient comparison.
No reset, no assumption of a later exact handoff. Even a successful
first slab does not certify the old .1 checkpoint or the missing
trajectory up to t=3. The known conditional analytical local horizon
from CLOCK38 is about .0005102; a shorter first slab does not improve
that existence horizon, although it can bound the error to a particular
reference.

CI trials: h=1/10000, 1/1000, 1/100, 1/10. Each compares the affine
and nonlinear paths with the same endpoints. Archive the defined
dyadic potential controls and all exact rational bounds.
Independent local pilot: 84 rational product/degree-elevation/derivative
checks passed; a numerical finite-Galerkin derivative comparison
on the reconstructed Gaussian potential had relative difference
1.5099562278354443e-12. CI additionally replays all five quadratic
product controls against small independent signed direct convolutions.
Full-size CI is pending; mathematical inequalities require independent
analytic review. No NHC registration, no proof promotion, no parent
edits, no new schedule. Actual R3 global entry remains UNKNOWN.
