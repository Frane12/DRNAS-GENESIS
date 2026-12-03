# NS GLOBAL-CLOSURE29 — adaptive high-band strain ledger

Research only, unforced incompressible R3, positive viscosity. This independently
extends the analytic obligations of ENERGY-CLOCK28 (#170, head
361303f7d3d0348ff9854c0ed1aa09f6bd37b9a1), and connects the signed transfer,
pressure and Fourier-tail investigations (GRAND10/11, #167/#168,
head be5ea483b947328b708b6b2f1b2c5adacfe973a8 for GRAND11; RESOLVENT26/27
on main 8bf3ae0). It does not import unmerged code or alter NHC, NEMESIS,
production memory, the registry or schedules. Not a general regularity proof.

## Conditional whole-space reduction

On every existing smooth interval let E=||u||_2^2/2, Z=||curl u||_2^2/2
=||S||_2^2, D=||grad curl u||_2^2, S=sym grad u, P=int omega^T S omega.
E'=-2 nu Z, Z'=P-nu D. Use the Betchov and Sobolev estimate documented
in ORCH16: P <= 2 M Z + 6 A D, A=||(lambda_2^+(S)-M)_+||_{3/2}.
Take a positive reference Z_* and a positive dimensional coefficient kappa.
Let R(t)>0 be piecewise constant, locally finitely switching on the smooth
maximal interval, with R^3<=kappa^2(Z_*+Z) almost everywhere. Orthogonal
Fourier projection separates S=S_lo+S_hi at radius R, with H=||S_hi||_2^2.
Use the unitary Fourier convention. Cauchy-Schwarz on the low ball gives
||S_lo||_infty <= R^(3/2) sqrt(Z) (the actual dimensional numerical
constant is sqrt(4 pi/3)/(2 pi)^(3/2)<1). Thus ||S_lo||_infty<=kappa(Z_*+Z).
Weyl's eigenvalue bound gives lambda_2^+(S) <= ||S_lo||_op+|S_hi|_F.

For a>0, (x-a)_+^(3/2) <= (3 sqrt(3)/16) a^(-1/2) x^2 for x>=0
(maximum of (x-a)^3/x^4 at x=4a). Consequently A^3 <= 27 H^2/(256 a)
if M=kappa(Z_*+Z)+a. Set a=192 H^2/nu^3 for H>0, and a=0 if H=0.
Then A<=nu/12, as 192>= (27/256)12^3=729/4. No omitted high modes,
finite-support assumption on the actual solution, or sampled-time inference.
It follows that

    Z' <= 2 M Z - nu D/2,
    log((Z_*+Z(T))/(Z_*+Z(0))) <= 2 int_0^T M dt.

The low contribution is bounded at a putative finite endpoint by
kappa(Z_* T+E(0)/(2 nu)). A sufficient NEW TARGET is uniform
int_0^T H_R(t)^2 dt < infinity on all smooth prefixes. This yields the
ENERGY-CLOCK28 weighted criterion with K=M/(Z_*+Z). Standard H1 continuation
then excludes that finite endpoint. No bound of H_R^2 follows just from
the total energy identity. Choosing R(t) is part of the proof obligation.

## Signed high-band ledger and pressure

On an interval with fixed R, let G=||grad S_hi||_2^2, N_R=
-2 <S_hi, sym grad P_hi[(u dot grad)u]> using real L2 pairing.
Then H'=N_R-2 nu G and G>=R^2 H. The direct pressure Hessian pairing
with S_hi vanishes by div div S_hi=0 and integration by parts; this does
NOT eliminate the role of pressure in local strain geometry or the
nonlinear velocity evolution. Equivalently use the Leray projected
velocity Fourier triads. Define F=H^2/(2 R^2). On fixed intervals,

    F'=(H/R^2) N_R - 2 nu H G/R^2
       <= (H/R^2) N_R - 2 nu H^2.

At each switch record J=F_after-F_before at the SAME velocity.
For any smooth prefix [0,T], including incomplete last interval,

    2 nu int H^2 dt <= F(0)-F(T) + sum J + int H N_R/R^2 dt.

It is sufficient to control the sum of positive jumps and the supremum
of the SIGNED cumulative transfer integral uniformly over all prefixes;
no replacement by sampled values or unsigned per-triad magnitudes.
Increasing R gives nonpositive J; decreasing R can have positive J
and cannot be silently discarded. These are explicit remaining PDE
obligations, not deductions from finite numerical or scalar tests.
The integral can also be estimated by any valid combined signed budget.

## Fixed-energy concentration obstruction

Take a real solenoidal Schwartz field with Fourier support in 1<=|xi|<=2,
E=1 and Z=2 (such fields exist by choosing transverse smooth Fourier
densities in shells on either side of sqrt(2), then adjusting weights).
Set u_q(x)=q^3 u(q^2 x). E stays 1, Z=2 q^4, support starts at q^2.
For fixed kappa and Z_*=1, q^6>kappa^2(1+2 q^4) implies ALL strain
energy is above every permitted cutoff. Then H=Z and the chosen high
threshold contribution a/(1+Z)=192 Z^2/(nu^3(1+Z)) diverges as q grows.
This refutes an energy-only uniform pointwise cap on THIS sufficient
spectral envelope, not on the optimal strain threshold or actual PDE
solutions. It is an initial-data scaling family, not a blow-up witness.

## Verification campaign

1. Exact rational finite scalar ledger fixtures, including both cutoff
directions, negative signed transfer, omitted-jump violations and a
fixed-energy annular scaling catalog. Independent polynomial-integral
replay and tamper rejection. Use the existing native CORE finite
selection helper and independent verifier (no CDCL fallback). A finite
UNSAT is not a continuous theorem.
2. Numerical periodic Galerkin proxies of two explicitly specified
divergence-free initial fields, no forcing, positive viscosity, dealiased
FFT, RK4, time/space refinement. Independently compare physical vortex
stretching with spectral production, the projected pressure pairing,
kinetic energy balance and the high-band storage identity. An explicit
cutoff-switch schedule tests bookkeeping; it is NOT evidence that the R3
adaptive cutoff condition is met. Numerical convergence and finite-prefix
budgets are diagnostics only. Archive measured errors, high-band tails
and signed transfer; retain UNKNOWN even if all CI jobs pass.
3. Next actual proof target: connect GRAND pressure/direction estimates
and full Duhamel residual envelopes to a uniform-in-prefix signed
high-band flux and jump bound for arbitrary whole-space smooth data.
No extrapolation from torus trajectories or scalar countermodels.
No certificate registration or promotion; independent analytic review
required. CI PR-only; common regression remains mandatory before merge.
