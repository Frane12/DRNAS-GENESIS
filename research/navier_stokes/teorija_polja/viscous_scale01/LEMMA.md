# Viscous reference scale and record magnitude ledger

Status: exact identities and conditional estimates, not a regularity proof.

Let R(t) be the running spatial vorticity maximum, nu>0, r_nu=sqrt(nu/R)
when R>0. The identity r_nu^2/nu=1/R defines a reference timescale.
It imposes no minimum vortex size, no sign on the local pressure Hessian
and no universal bound on the smaller scales.

For s=Delta p, angular cancellation of the pressure kernel gives

    |J(0,r_nu)| <= nu H/(2 R),

where H is the supremum of the operator norm of Hess s in the ball.
This is a fixed-time bound conditional on H, not a uniform-in-time bound.
For r_nu<delta, the outer annulus energy estimate is

    |J(r_nu,delta)| <= Z R^(3/2)/(pi nu^(3/2)).

Because R can grow, the energy inequality alone does not integrate this
moving-annulus estimate. Fixed outer shells remain energy integrable.

For omega=r xi and r>0, the full magnitude equation is

    D_t r = a r + nu Delta r - nu r |grad xi|^2,
    a = xi^T S xi.

At a true spatial maximum of r, Delta r<=0. At an increasing record,
using m=r^2+eps^2 and D=R^2+eps^2,

    L' = a_eps + nu r Delta r/m - nu r^2 |grad xi|^2/m <= a_eps.

The viscous terms in this equation and in the weighted-strain equation
are different and must not be added as independent damping twice.
For sampled grid maxima, both transport and Galerkin projection remain
in the exact magnitude ledger; radial diffusion need not be nonpositive.

The observer evaluates spherical near-pressure contributions in
[0,r_nu/2], [r_nu/2,r_nu], [r_nu,2r_nu], [2r_nu,delta],
with radii clipped to the fixed outer delta=0.75 and clipping logged.
It reports signed cumulative normalized supply, net weighted-strain
viscosity, separate magnitude diffusion and direction damping, and
r_nu/dx and r_nu*k_max. All moving radii are evaluated instantaneously.
Values below the resolved grid scale are finite-polynomial diagnostics,
not evidence of continuum suppression.

The target is a uniform upper bound for the signed cumulative combined
source, not merely a small ratio or small inner ball in one simulation.
