# NS-R3-COVER-01 — controlled open neighborhoods on the whole space

Research note, not a proof of universal regularity. Unlike the IRS periodic
benchmarks, this statement concerns the unforced incompressible system on R^3.
The numerical script audits rational sufficient bounds, not the analytic
PDE theorem or a discretized solution. Independent mathematical review needed.

## Definitions and perturbation criterion

Use the Fourier convention f_hat(xi)=(2*pi)^(-3) integral exp(-i*x.xi) f(x) dx,
so products transform into convolution without an extra constant.
Write X_j(f)=integral |xi|^j |f_hat(xi)| dxi (Euclidean vector norm).
Take viscosity nu>0, real solenoidal Schwartz initial data u0.
For any smooth real solenoidal reference v with residual
R=v_t-nu Delta v+P div(v tensor v), set w=u-v. Here P is the Leray projection.
The Fourier multiplier norm of P is <=1. For solenoidal a,
the convolution bound for P(a dot grad)b gives
X_-1(P(a dot grad)b) <= X_0(a) X_0(b), since
a_hat(eta) dot (xi-eta)=a_hat(eta) dot xi.

The Fourier norm estimate (on the local strong solution, justified by
regularization) is

dX/dt + nu Y <= X_0(w)^2 + 2 X_0(v) X_0(w) + X_-1(R),

where X=X_-1(w), Y=X_1(w). Cauchy-Schwarz yields X_0(w)^2<=XY.
Young's inequality yields
2 X_0(v) sqrt(XY) <= nu Y/4 + (4/nu) X_0(v)^2 X.
While X<=nu/4, it follows that

dX/dt + nu Y/2 <= (4/nu) X_0(v)^2 X + X_-1(R).

If J=integral_0^infty X_0(v)^2 dt and
F=integral_0^infty X_-1(R) dt are finite, and

    (epsilon+F) exp(4 J/nu) < nu/4,

then for every admissible w0 with X_-1(w0)<=epsilon, Gronwall gives
a strict bound below the bootstrap cap. Continuity prevents a first
crossing. Integrating the inequality gives finite integral of Y; for
the heat references below, integral X_1(v) is also finite. Thus
integral ||grad u||_infinity dt is finite on every finite interval.
The usual smooth Sobolev continuation estimate (or the critical Fourier
local existence/continuation criterion) extends the strong solution.
This does not assert that every datum admits a useful reference.

Background: Lei and Lin, Global mild solutions of Navier-Stokes equations,
Communications on Pure and Applied Mathematics 64 (2011), 1297–1304,
doi:10.1002/cpa.20361. For local existence/continuation in X^-1 see
the discussion of Theorem 1.2 in doi:10.1515/math-2021-0060.
The sufficient estimate above is derived explicitly here with a
specified Fourier normalization; no assertion of novelty.

## Explicit non-small three-dimensional neighborhoods

Choose M>0, 0<gamma<=1/16, delta=gamma^2.
Let f be any smooth even nonnegative density of integral 1 supported in
the union of the two boxes 1<=|xi1|<=2, |xi2|,|xi3|<=delta.
Require its first-coordinate marginal to be bounded by 2.
Such densities exist: take an even smooth density in the two intervals
with marginal <=2 and smooth normalized transverse bumps.
Let

    a(xi)=(-xi2/xi1,1,0),    v_hat(0,xi)=M f(xi) a(xi),
    v_hat(t,xi)=exp(-nu |xi|^2 t) v_hat(0,xi).

This is real, solenoidal, Schwartz in space, and genuinely permits
dependence on all three coordinates. Since |xi|>=1 and |a|<=1+delta,

    J <= M^2 (1+delta)^2/(2 nu).

The reference is the heat evolution, not assumed to solve nonlinear NS.
Its full residual is P(v dot grad)v. Let eta,zeta be independent
frequencies distributed with density f, xi=eta+zeta. The convolution
integrand for X_-1(R) contains
|a(eta) dot zeta| |a(zeta)| / |eta+zeta|.

Because a(eta) dot eta=0, this ratio without |a(zeta)| is <=1+delta.
Also |a(eta) dot zeta|<=3 delta.
On |eta1+zeta1|>=gamma it is therefore <=3 delta/gamma.
The complementary set has probability <=4 gamma from the marginal bound.
No output frequency, including near-zero frequency, is discarded.

Consequently

    F <= M^2 (1+delta) [4 gamma (1+delta)+3 delta/gamma]/(2 nu).

As gamma tends to zero, F tends to zero while J remains bounded
for each fixed M. Choose gamma sufficiently small and epsilon>0
sufficiently small to satisfy the perturbation criterion. This proves
a family of nonempty neighborhoods, not simply individual trajectories.
For the explicit data, |xi|<3 and |a(xi)|>=1, so for every perturbation
in the neighborhood X_-1(u0)>=M/3-epsilon. In particular M>3nu
and sufficiently small epsilon give classes outside the usual
X^-1 small-data ball. M is arbitrary, so these classes have unbounded
critical norm as a family. The radii from this conservative estimate
can be extremely small, and the Fourier supports extremely narrow.

## Exact arithmetic and scope

The script uses gamma=2^(-j), delta=2^(-2j) and a rational epsilon.
Since ln 2>2/3 (e.g. the positive atanh series for ln 2),
exp(4J/nu)<=2^ceil(6J/nu). The bounds are compared with nu/4
in rational arithmetic, and tampered records, broad bands and excessive
perturbations are rejected. The output is an audit of the stated
sufficient condition only. Failure of the bound is UNKNOWN, not blow-up.

Rotations, translations and Navier-Stokes scaling give more neighborhoods,
but there is no argument that they cover all smooth solenoidal data.
A generic broad-spectrum datum need not be near any of these packets.
Density of tested centers alone is not coverage, since admissible radii
may shrink. Proving coverage would require additional families and a
uniform or otherwise exhaustive argument. No NHC registration or
universal regularity verdict is authorized.
