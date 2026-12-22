# DRNAS CAUSAL-MEMORY07

Use a single initial time a for the entire trajectory, with no reset during
overlap or recharging. No new DNS or fitted coefficients. On a smooth
positive-Z prefix, dτ=Z dt, Q=Z'/Z², L=νM1/Z², X=ν²M2/Z³,
Y=ν³M3/Z⁴, T=ν²N2/Z⁴. A nonnegative retarded state is

    R_+(τ)=Z(τ)^−3 [Z(a)^3 R0+∫_a^τ Z(s)^3 T_+(s) ds],
    P_+(τ)=Z(τ)^−2 [Z(a)^2 P0+2∫_a^τ Z(s)^2 R_+(s) ds].
    (R_+)_τ=T_+−3Q R_+; (P_+)_τ=2R_+−2Q P_+.

P0=R0=0 means post-start memory. P0=0, R0=X(a) encodes the
known initial gradient stock, not an assumed future contribution.
P0>0 encodes prehistory not determined by one initial field.

## Exact collapse of the nested lag

For K_j(b,s)=(Z(s)/Z(b))^j,

    K₂(b,s)K₃(s,r)=Z(r)^3 / [Z(b)^2 Z(s)].

Hence dτ_s/Z(s)=dt_s collapses the nested kernel exactly to physical
lag. For zero initial memory,

    P_+(b)=2ν²/Z(b)² ∫_(t_a)^(t_b) (t_b−t) [N2(t)]_+ dt.

The L decomposition contains −P_+. The full signed N2 and M3
contributions are −2ν²∫(t_b−t)N2/Z(b)² and +4ν³∫(t_b−t)M3/Z(b)².
Since N2−2νM3=M2', integration by parts gives

    ∫(t_b−t)M2' dt=−(t_b−t_a)M2(a)+∫M2 dt.

The initial-stock contribution −2ν²(t_b−t_a)M2(a)/Z(b)² cancels
the boundary exactly. The net is −2ν²∫M2 dt/Z(b)²: ordinary viscous
loss on the true M2 stock, not an independent extra brake. Lower
L at fixed B/Z² *increases* Q=B/Z²−L; +2X in Q_τ cannot be read as
direct attenuation of J+. A physical lag on the fixed trajectory
also does not predict the response to changing viscosity.

## Negative controls and remaining proof condition

Let F0=(Q_+ +L)/2. Adding P_+/2 restores the delayed loss to storage;
subtracting it unconditionally may give negative storage. Clipping yields
F_c=(Q_+ +(L−P_+)_+)/2≥0, with exact a.e. derivative

    (J_++F_c)_τ = (1/2) 1_(Q>0) G
                  +(1/2) 1_(L>P_+) (L_τ−(P_+)_τ).

G=(B'−(νM1)')/Z³. At a first-contact boundary use the right
positive-part derivative in jet tests. On saturation P_+≥L the
open signed G obligation returns. With zero memory the initial
rate is unchanged. For physical preload R0=X(a), the initial
rate changes by +X(a) for adding and −X(a) for subtracting the
clipped memory, and all 13 archived adverse jets remain strictly
positive in both cases. This is a finite exhaustive rational check
of the pinned witnesses, not a new SAT solver invocation and not
a global NS counterexample. No conclusion about later viscous
dominance follows from initial positive rates alone.

Under R³ scaling with ν fixed, M2→λ⁵M2, N2,M3→λ⁷, Z→λZ,
and physical lag and its integration each scale λ⁻². P_+ and F
scale λ, R_+ and energy-clock storage rate scale λ². No
energy-only scale bound follows.

## Archive decisions

Replay the pinned MOMENT04, COUPLED05 and CAUSAL06 MIX48, half-dt
MIX48 and MIX64 receipts. Keep phase-separated positive input and
debit changes without resetting memory. Terminal N2+ and M3 lag bins
are sampled contribution ages, not causal onset times. Compare the
physical lag quadrature and the signed integration-by-parts identity
against the direct measured M2 stock; carry all existing tail and
projection warnings. None of the periodic results controls the
signed full U=B'/Z³ (stretch, deformation, pressure, transport,
viscosity) across infinitely many records of one unforced R³ flow.
