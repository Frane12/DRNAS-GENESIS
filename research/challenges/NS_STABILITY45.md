# STABILITY45 — signed weighted H1 error stability and exact heat reference

Parent: RESIDUAL44 PR #190, head ce34075a8090fb0f33a350e2ec397f01f74638e3.
Use CERT43 run 47067801461 compact dyadic potentials and RESIDUAL44 run
47069420502 exact residual receipts. Match SHA256 of both potentials before
using a receipt. This is an a posteriori bound experiment, not a proof of
the actual +8 whole-space trajectory.

## Signed energy estimate

On any smooth R3 prefix set e=u-U, where U is a solenoidal reference and
r=P_Leray[U_t+(U.grad)U-nu Delta U]. Let X0=||e||2, X1=||grad e||2,
X2=||Delta e||2, y=lambda X0^2+X1^2, lambda=k^2>=1.
For the reference define upper bounds over the complete slab:
mu>=sup lambda_max(-sym grad U), G>=||grad U||_F,infinity,
H>=||grad^2 U||_F,infinity, R>=||r||2. Use mu>=0.

Testing the error equation against lambda e-Delta e, incompressible
transport by U and the L2 self-advection cancel. Differentiated U transport
and differentiated e.grad U contribute two quadratic strain terms bounded
by mu X1^2 each. The remaining Hessian term is <= H X0 X1. Thus

    y'/2 <= lambda mu X0^2 +(2mu-lambda nu) X1^2
             + H X0 X1 + c X1^(3/2) X2^(3/2)
             + lambda R X0 + R X2 - nu X2^2.

The homogeneous Fourier Cauchy-Schwarz estimate is
||e||inf <= (2*pi)^(-1/2) sqrt(X1 X2) <= (2/5)sqrt(X1 X2).
Indeed integrate 1/(alpha |xi|^2+|xi|^4) with the unitary Fourier
normalization, then optimize alpha. This avoids the previous fixed
smallness cutoff. Young's inequality allocates half of the X2 dissipation
to R X2 and optimizes the remaining nonlinear term. With eta>0:

    y' <= A y+B+C y^3
    A=2 max(mu,2mu-lambda nu)+H/k+eta
    B=R^2(1/nu+lambda/eta)
    C=27/(625 nu^3).

For a second route integrate the Hessian term by parts; one strain term
cancels, and the remaining cross term is <= G X0 X2. For kap>0 apply
(G X0+R)^2 <= (1+kap)G^2 X0^2+(1+1/kap)R^2. The same cubic coefficient
works with

    A=2mu+(1+kap)G^2/(nu lambda)+eta
    B=R^2((1+1/kap)/nu+lambda/eta).

Both estimates keep transport cancellation and diffusion; neither assumes
that a particular measured negative strain or dissipation persists. The
positive part of the linear bound may still be very pessimistic.

For y0<Y, first crossing requires at least
integral_{y0}^Y ds/(A s+B+C s^3). A rational right Riemann sum (all terms
rounded down) lower bounds this time because the denominator is increasing.
Use strict time comparison, not approximate ODE integration. At a compact
endpoint the conditional gate uses ||U||2+sqrt(Y)/k and
||curl U||2+sqrt(Y). Test a finite weight/Young parameter catalog and report
both a fixed H1 cap (the previous 5nu/2 cap) and the larger conditional
endpoint cap. The three compact slabs have UNKNOWN actual start errors;
the zero-start comparisons cannot be concatenated or treated as certified
existence. Changing weights between slabs would also need explicit conversion.

## Whole-space upper bound on compressive strain

Reconstruct the exact archived dyadic compact fields. Their Fourier series
on the box and zero extension give the actual reference derivatives. Compute
each symmetric strain coefficient with signs preserved. Approximate roots
of unity with 24-bit dyadic rational sine/cosine values, using degree
40/41 Taylor bounds with the verified rational pi interval. Fold Fourier
indices modulo the grid and use separable exact integer DFT matrix products.
The product root error is bounded by (1+2/2^24)^3-1 times the coefficient
row sums. At each grid node bound -lambda_min(S) using Gershgorin then
exact integer Sylvester positive-definiteness checks. No floating
eigenvalue is required. Between nodes use trilinear interpolation:
the entrywise error is at most h_theta^2/8 times the sum of the three
second-derivative sup bounds, evaluated by Fourier absolute coefficient
sums. Convexity of -lambda_min and the max row-sum perturbation bound
give a continuum upper bound. Multiply by the upper physical q=2*pi/L;
also take the minimum with the independent Fourier row-sum/trace-free
Frobenius upper bound. For affine time interpolation use maxima of
endpoint bounds, by convexity. G,H use conservative Fourier L1 sums.
The grid evaluates the exact reference, not the unknown true solution.

## Initial R3 reference without affine mismatch

Use the exact heat evolution U(t)=exp(nu t Delta)u0 of the original
Gaussian potential velocity. It is finite energy, solenoidal, U(0)=u0,
and its time derivative cancels diffusion exactly. Heat convolution
contracts the sup norm of each derivative tensor and the L2 curl norm.
The Gaussian Fourier modes provide exact upper moments for derivative
orders 0,1,2: if xi=k+N(0,sigma^-2 I), use
E|xi cross e_i|^2=|k|^2-k_i^2+2 sigma^-2,
E|xi|^2=|k|^2+3 sigma^-2,
E|xi|^4=|k|^4+10|k|^2 sigma^-2+15 sigma^-4.
Cauchy-Schwarz gives the derivative sup sums. For the heat reference
R<=||U||inf ||curl U||2. This removes the artificial initial affine
time derivative and linear diffusion residual. Apply the same signed
comparison with zero initial error. Separately report the CLOCK38 analytic
smooth-horizon lower bound (about 0.0005102). Neither this nor the heat
reference alone gives a certified handoff to the compact field at t=.1.
The next step needs a nonlinear reference on a short initial slab and
certified overlap with the next reference.

CI: three archived compact slabs, exact root/strain/cubic comparison
controls, initial heat-reference estimate. All analytic inequalities
require independent mathematical review; finite controls check the
arithmetic, not universal PDE statements. No new schedule, no change to
parents, no proof promotion; actual global regularity UNKNOWN.
