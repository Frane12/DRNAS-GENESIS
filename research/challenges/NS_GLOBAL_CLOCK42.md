# NS-SAT GLOBAL CLOCK42 — global barrier counterexample oracle

Extension of the existing NS-SAT orchestrator, issue #153 and GRAND01–03.
No second schedule, no replacement of the NS equation, no CDCL fallback.
The native scheduler authorizes three pinned workers, each of which runs
audited native SAT/UNSAT queries over its complete rational exponent panel.
The real-exponent polygon is analyzed separately by exact rational arithmetic.

## Target in the actual continuum

Unforced incompressible NS on R3, viscosity nu>0, smooth finite-energy
solenoidal initial data, on any existing smooth interval. Define E=||u||_2^2/2,
Z=||curl u||_2^2/2, D=||grad curl u||_2^2, P=int omega.S.omega.
Then E'=-2 nu Z and Z'=P-nu D. Let Z_ref>0 be fixed from the datum.
An exact sufficient finite-horizon continuation condition is

    integral_0^T (P-nu D)_+/(Z+Z_ref) dt <= C(T,u0,nu) < infinity

uniformly over smooth prefixes of the putative maximal interval. Indeed,
the derivative of log(1+Z/Z_ref) is (P-nu D)/(Z+Z_ref); bounding its
positive part bounds Z and, with energy, the H1 continuation norm.
This condition is not established by CLOCK42. A signed Lyapunov correction
with a datum-dependent lower bound, as in GRAND01/02, may yield the same
conclusion without bounding this positive-part clock. Do not equate the
sufficient criteria or assert that all regular flows have monotone Z.

## New negative result in a scalar relaxation

Use normalized viscosity 1 and s=1-t, 0<s<=1. For 0<p<1, put

    Z=L*s^(-p), D=L*s^(-q)
    E=2L+2L/(1-p)*s^(1-p), P=D+p*L*s^(-p-1).

All satisfy the two exact scalar balance identities, E>=2L, finite integral
of Z and divergent Z as t approaches 1. ED>=2Z^2 if q>=2p. The standard
stretching bound P^4<=K*Z^3*D^3 (K>0 arbitrary) holds provided

    q<=3p, 3(p+q)>=4(p+1), K*L^2>=16.

Proof: bound P<=L(1+p)*s^(-max(q,p+1)), then compare exponents and
prefactors. Choose L to meet the last condition, not to assert an empirical
Sobolev constant. If desired the scalar higher budget identities can be
extended by H=J=0, W=D^2/Z, N=D'+2W; no upper bound for N is assumed.
These are not realized velocity fields or PDE solutions.

In particular p=3/4, q=2 gives P/D=1+(3/4)*s^(1/4) -> 1 from above,
while Z diverges. Even the integral of Z*(P/D-1) is finite. Thus
ratio convergence to 1, finite energy, and that weighted ratio exposure,
together with the encoded standard scalar bounds, cannot exclude
singularity in the *relaxation*. The log-enstrophy defect
D*(P/D-1)/Z=p/s diverges logarithmically. The result is not a
counterexample to global NS regularity or to a separate geometric theorem.

## Finite and continuous search

For each panel n=4,8,16 use p=i/n in [1/2,1) (only odd i for n>4)
and all q=j/n in [1,3]. Panels contain 18,34,132 distinct pairs.
Each of 12 candidate clocks has the form Z^a D^b (P/D-1)^c.
An integrand proportional to s^(-e) is integrable iff e<1, where
e=a*p+b*q+c*(p+1-q). Equality is divergent. Query native CORE for a
relaxed blow-up witness with a finite proposed clock (SAT = witness in
this relaxation; UNSAT = no witness in the encoded panel). Also query
whether the ratio tends to one and whether the energy-weighted ratio
excess is finite simultaneously. Independent model/proof replay and six
tamper controls per panel. No solver timeout becomes UNSAT.

The full real-exponent family defined by the sufficient scalar constraints
above has closed polygon vertices (1/2,3/2), (4/5,8/5), (1,2), (1,3).
For ratio convergence to one restrict q>p+1, whose closure is the triangle
(1/2,3/2), (1,2), (1,3). Since (3/4,2) is strictly interior, any strict
linear clock violation at a closure vertex has a rational interior
witness; p=1 is never an actual admissible profile. The exact infimum at
vertices distinguishes a finite-grid exclusion from an exclusion in the
specified real-exponent scalar family. Neither covers all NS solutions.

## Integration and next obligations

- Existing GRAND01/02 concentration and multiscale counterexamples:
  use the energy, enstrophy, signed stretching and palinstrophy budgets.
- GRAND03, strain-tail and dynamic clock: direction coherence and
  stretching depletion are separate missing *dynamical* constraints.
- Signed helical/mixed-helical and dyadic workers: keep signed transfer,
  cross interactions, low-frequency outputs and the entire tail.
- IRS/Taylor/resolvent/marginal workers: preserve all residuals, carried
  errors, exact scopes and no-reset continuum passage.
- Vortex exposure/YOYO and forced/MHD analogies are exploratory; no T3
  or modified-PDE certificate is imported into a whole-space theorem.
- Existing hourly schedule and native selection remain unchanged; PR
  matrix runs all three panels alongside existing frontier regressions.
  Source hashes bind documentation as provenance, not mathematical proof.

Next: add separately derived whole-space dynamic strain/pressure-Hessian,
directional coherence or signed-flux inequalities as necessary constraints
on the surviving relaxed trajectories. Reject any that do not survive
scaling/realizability attacks; a numerically observed sign is not a premise.
If the resulting relaxation is UNSAT, prove its coverage of every possible
singularity trajectory independently. No global proof from finite SAT.
The final gate remains independent analytic and NHC review; global
regularity UNKNOWN.

Native worker source pin: a6eb8217208c14a01fb9513707abd6683fc2f31d.
