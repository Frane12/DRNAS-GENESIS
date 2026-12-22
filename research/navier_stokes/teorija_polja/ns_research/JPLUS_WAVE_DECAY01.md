# JPLUS-WAVE-DECAY01 — signed cost of repeated growth episodes

Unforced 3D periodic NS; preserve the reference initial data/ν/amplitude
of JPLUS-RICCATI01. Standard MIX A=4, ν=1/60, dt=.002.
Extreme MIX A=8, ν=1/80, dt=.0008. Both to T=3:
48,64,96 grids, same dt; independently halve dt on 48 for each.
128 and longer horizons are follow-up only if the final episode remains
open or spectral/rate convergence remains unresolved. Two separate random
stress seeds search for growing later episodes, not just validating decay.
No claiming resolution independence from finite grids.

Reuse the existing CAPTURE paired solver, B split, signed clock from
JPLUS-RICCATI01, and scale observer. Do not duplicate the solver.
For the original MIX32 and extreme MIX48 horizon, download matched
JPLUS-RICCATI01 artifacts and re-analyze directly, no repeat DNS.
Reuse its verified GENESIS/NEMESIS NEW and REPLAY receipts. For shell
Riccati compatibility, invoke the existing exact SHELL-INVARIANT03 budget
and derivative functions at 15 reference snapshots; SHELL-RICCATI04
was not available as a separate published revision when this was prepared.
This adapter computes its Q and G* normalization without re-running all
129 time points. It does not certify the rounded reference trajectory.

## Exact wave identity (continuum smooth interval)

H=B−νP=Z', Q=H/Z², G*=(B'−νP')/Z³, dτ=Z dt.
For each connected component I_n=(a_n,b_n) of {Q>0},
ΔJ_n=∫_{I_n} Q² dτ. The exact identity is

2ΔJ_n = ∫_{I_n} G* dτ − Q(b_n)+Q(a_n).

A closed wave starting and ending at Q=0 has ΔJ_n=(1/2)∫ G*.
An open terminal wave has a nonnegative endpoint Q that must be carried,
not reset. The first interval may start with Q(0)>0. No monotone ratios
are assumed. For a finite prefix, with Q_+ the positive part,

Q_+(τ)+2Σ ΔJ_n(τ) = Q_+(0)+∫₀^τ 1_{Q>0}G* dσ.

The exact energy-clock identity E'=-2νZ gives ΔE_n=2νΔτ_n;
ΣΔτ_n≤E0/(2ν). Define q_rms,n²=ΔJ_n/Δτ_n. Then

ρ_n=ΔJ_{n+1}/ΔJ_n =
 (Δτ_{n+1}/Δτ_n)(q_rms,n+1²/q_rms,n²).

This determines whether a lower cost is shorter duration, smaller
normalized excess, or both. It does not alone enforce decay.

## Sufficient analytic targets (open, not assumptions)

For each positive wave ΔJ_n ≤ sup_{I_n}Q² · Δτ_n.
Uniform control of active Q would immediately imply summability via finite
clock; more generally it suffices to control the sum of these products.
The pointwise Riccati damping target with an integrable nonnegative
remainder K(τ) on active intervals is
 G* ≤ (2−ε)Q²+K(τ), ∫₀^{τ(T)}K≤C(data,ν,T), ε>0.
Then εΣΔJ_n ≤ Q_+(0)+C independent of the number of waves.
A signed cumulative variant suffices; no monotone decay is necessary.
Bounding net signed source via the PDE is the unresolved obligation.
Scalar polynomial pulse countermodel gives finite clock with ΔJ_n doubling
while satisfying Q'=G*−2Q² and all endpoint equalities. This is **not**
an NS solution; it rules out relying on the scalar identity alone.
The summable 1/n² sequence also shows a uniform geometric ratio is not necessary.

## Physical signed source

The full identities in JPLUS_RICCATI01 remain unchanged. Preserve
pressure Hessian trace / deviatoric anisotropy, alignment variance,
viscous coupling, spatial transport and projection residuals.
The directional-vorticity dissipation fraction and flatness track geometry,
but are not proof of causal de-coherence. Distinguish signed vs absolute
contributions; neither individually controls the sum. Cumulative shells
|k|≥k0 exchange energy via signed flux Π and have viscous loss D;
do not add nested bands as if disjoint or mix time-shell integrals with
energy-clock-normalized G*. Report both. Compare energy allocation and
normalized excess for first and second wave to explain the earlier
0.014% in standard MIX as a sampled observation. Repeat with resolved runs.
Test all wave ratios, flag >1 and distinguish incomplete endpoints.
The artifact contains CSV of signed terms by episode, shell transfer,
Q,G*, plots of Q/Z/tail/geometry, logarithmic wave costs and signed terms.
Warnings, independent FFT agreement and quadrature residuals are numerical
checks, not rigorous continuum enclosures.
