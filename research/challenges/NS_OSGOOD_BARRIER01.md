# R3 OSGOOD-BARRIER01 — a weaker continuation target with an adversarial gate

Research directive: assist the existing DRNAS orchestrator toward a potential
global result, using current research, without equating a finite experiment
with an all-data theorem. Parent main is
`5d086b0bb21e100a8cce0c2ffc2d00aff4434395`. This extends the energy clock of
DYNAMIC28 and the signed-prefix obstruction of CLOCK38. It does not import
ADAPTIVE53's unfinished local trajectory as a premise. One new registered
route, the existing native scheduler and proof-chain gate, no new schedule.

## Conditional continuum reduction

Consider the original unforced incompressible NS equation on R3, constant
viscosity nu>0, smooth decaying divergence-free initial data, and only its
existing smooth maximal interval. Set E=||u||_2^2/2, Z=||curl u||_2^2/2,
D=||grad curl u||_2^2, P=int omega^T S omega. Then

    E'=-2 nu Z,       Z'=P-nu D.

The zero datum is trivial. Otherwise fix E0=E(0)>0 and Z*=nu^4/E0. Define

    s(t)=(E0-E(t))/E0,           0 <= s(t) <= 1,
    L(t)=1+log(1+Z(t)/Z*),
    k(t)=E0 (P(t)-nu D(t))/(2 nu Z(t)(Z(t)+Z*)).

On nonzero smooth intervals, ds/dt=2 nu Z/E0 and exactly dL/ds=k. These
quantities are dimensionless and invariant under the NS scaling
u_lambda(x,t)=lambda u(lambda x,lambda^2 t), with fixed nu. Negative
production is retained. No reset of E0, reference scale or accumulated clock
is allowed. If the flow becomes identically zero, uniqueness gives the
trivial continuation and division by Z is unnecessary.

Suppose a finite C=C(u0,nu)>=0, fixed independently of future norms and final
time, satisfies k<=C L^p on **every existing smooth prefix**, with 0<=p<=1.
Dividing the differential inequality and integrating gives

    p<1: L(t)^(1-p) <= L(0)^(1-p)+(1-p) C s(t),
    p=1: L(t) <= L(0) exp(C s(t)) <= L(0) exp(C).

Hence Z<=Z* [exp(L(0) exp(C)-1)-1] for p=1. Energy and this enstrophy
bound give uniform H1 control, excluding a finite smooth maximal endpoint
by standard H1 local continuation. The analytic implication is elementary;
its premise for arbitrary NS data is **not established** here. No novelty
claim is made. Compared with a constant bound on k, allowing k<=C L is a
weaker pointwise hypothesis and therefore a useful additional search target.

For p=2, the comparison only yields

    1/L(t) >= 1/L(0)-C s(t).

A positive uniform margin is sufficient, for example C L(0)<1 for the
complete remaining energy budget. Equality is not admitted. Without such
a margin, finite energy alone does not close this estimate. More generally
the relevant Osgood integral is int_[L0,infinity] dl/l^p, divergent exactly
for p<=1. These infinity statements follow from integration, not SAT scans.

The signed, potentially weaker next target is

    sup_T int_0^T (P-nu D)/[(Z+Z*) L] dt < infinity

over all existing smooth prefixes, with a bound derived from u0 and nu.
The integrand is exactly d(log L)/dt. It cannot be bounded by defining a
correction from an unknown future integral: a PDE-specific independent
geometric/flux estimate is required. This is a reformulation of the missing
bound, not a way of obtaining it for free.

## Exact scalar negative control

Choose dimensionless E0=nu=1, C=1, L0=2, and L(s)=2/(1-2s) for 0<=s<1/2.
Then dL/ds=L^2, E=1-s>1/2, Z=exp(L-1)-1, and

    t(s)=1/2 int_0^s [exp(L(r)-1)-1]^(-1) dr.

This increasing time has a finite limit; dE/dt=-2Z, while Z diverges.
Thus a p=2 clock bound and finite energy budget alone permit a scalar
blow-up relaxation. It is **not an NS velocity field, nor a PDE singularity**.
Thirteen rational clock points and strict-gate tests check the implementation;
the displayed identity provides the continuum scalar argument.

## GENESIS candidate catalog and NEMESIS concentration

Use the inherited exact compact C3 solenoidal field from ORCH15. Recompute
E,Z,P,D in the separate GRAND01 moment routine, including the sign of P.
At fixed amplitude 10000 use

    u_q(x)=q^3 u(q^2 x),
    E_q=E, Z_q=q^4 Z, P_q=q^9 P, D_q=q^8 D.

Both velocity signs, viscosities 1 and 2, training scales 1,2,4,8 and held-out
scales 16,64,256 are evaluated. This is a scale holdout of one inherited
shape, not independent families of physical flows. For each p=0,1,2 fit a
conservative integer C from training, then freeze multipliers 1,2,4. The
18 candidates are challenged by increasing dyadic q<=2^128 until an exact
strict violation is found, or the budget fails explicitly.

No floating logarithm is trusted. If 2^n<=1+Z/Z*<2^(n+1), use

    1+2n/3 <= L <= n+2,

from 2/3<log(2)<1. Training passes only if k<=C L_lower^p; refutation is
accepted only if k>C L_upper^p. Inconclusive brackets stay UNKNOWN.
Since k_q grows linearly in q at positive initial stretching whereas
L_q=O(log q), any fixed finite energy-only C fails on this family for
p=0,1,2. A strict finite witness supports a scoped refutation of its frozen
C. It does **not** refute a coefficient depending on the complete initial
datum or a temporal cancellation estimate for a single solution.

The computed fields are C3, not Schwartz. A separate analytic smoothing
argument can extend strict initial-moment violations to smooth compact
solenoidal data: mollify the vector field, preserve divergence, and normalize
its L2 norm back to the fixed energy. H2 convergence preserves the displayed
moments and strict inequalities. This step requires independent mathematical
review; the arithmetic evidence remains explicitly C3-scoped.

## Evidence and remaining work

The existing CORE decides finite selection queries and independently checks
the resulting SAT models/UNSAT certificates. Source, catalog and certificates
are SHA256-bound. A separate replay checks moment scaling, the clock identity,
logarithm enclosures and frozen coefficients. Deliberate alterations must be
rejected. The empty-catalog UNSAT is only a solver control.

`SAT`: candidate satisfies the stated initial inequalities and conditional
analytic target. `UNSAT`: no survivor of the encoded finite concentration
test. Neither means a global PDE theorem. Global regularity and a
datum-dependent uniform temporal bound remain UNKNOWN; no NHC registration.

Next mathematical task: derive the uniform signed Osgood-clock estimate from
nonlocal strain geometry and signed transfer with the entire frequency tail,
or refute a precisely stated proposed bound. Continue actual ADAPTIVE prefixes
separately with their full carried errors. A local prefix does not discharge
the uniform-time or all-initial-data obligations.

Primary background (not sources of a claimed new result):

- [Fefferman, official problem description](https://www.claymath.org/wp-content/uploads/2022/06/navierstokes.pdf).
- [Tao, local well-posedness notes](https://terrytao.wordpress.com/2018/09/16/254a-notes-1-local-well-posedness-of-the-navier-stokes-equations/).

Local checks: `python research/challenges/test_ns_sat_osgood_barrier01.py`.
Execute the registered route through `ns_sat_orchestrator.py plan --only
R3-OSGOOD-BARRIER01`, then `execute` with its exact pinned worker checkout.
Replay archived arithmetic with `ns_sat_osgood_replay01.py candidates.json`.
