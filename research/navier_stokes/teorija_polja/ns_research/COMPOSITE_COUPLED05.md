# DRNAS COMPOSITE-COUPLED05 — full signed record and moment budget

Archive-only replay of run 51012972864. No new DNS or coefficient fitting.
The PR checks independently replay all three matching artifacts, waiting at
most 60 minutes for the existing source jobs; no additional simulation is
started. Compare equal time horizons and identical initial fields. Retain
the original numerical warnings.

## Exact coupling

Use unforced smooth NS, Z=||ω||²/2, dτ=Z dt, H=B−νM1, Q=H/Z²,
G=(B'−νM1')/Z³. For Z>0, Q_τ=G−2Q² and J+=∫Q_+² dτ.
The derivative of the positive part is taken a.e.:

    2 ΔJ+ = −ΔQ_+ + ∫ 1_(Q>0) G dτ.

A cycle is first upward crossing of zero following strict negative Q to
the next such upward crossing. It contains the active excursion and
subsequent inactive time; only active time contributes to the identity.
An initial active partial excursion and an unfinished terminal cycle are
not counted as completed cycles. Separate ledgers record both active
and inactive terms. Enstrophy doublings use first hits of 2^j Z(0), not
resetting the accumulated history at temporary falls. The complete elapsed
interval, including any inactive gaps, is retained.

On saved trajectories, interpolate Q, Z and each G component linearly
in energy time, align first hits and zeros to within that *reconstruction*,
and integrate the resulting linear components and Q_+² exactly intervalwise.
The reported remaining identity defect is sampled, not an interval bound
or a validated crossing count.

The ledger uses separate B' transport/stretch, deformation, pressure
trace and deviatoric, viscosity, and B' remainder. Pressure's trace subterms
are not added again. Subtract νM1' using signed nonlinear and signed viscous
channels plus its own remainder (therefore minus the viscous derivative
in that ledger is positive). Negative or positive **net** figures are
interpreted together with their residuals. A local marker-budget cancellation
or moving-boundary flux is not a term in the global G sum.

## Normalized moment ladder

With fixed ν, A_j=ν^j M_j/Z^(j+1), T_j=ν^j N_j/Z^(j+2), A0=2,
on smooth prefixes:

    (A_j)_τ = T_j − 2 A_(j+1) − (j+1) Q A_j.
    A_j² ≤ A_(j−1) A_(j+1).
    (A_j)_τ + (j+1) Q A_j + 2 A_j²/A_(j−1) ≤ T_j, for j≥1.

In particular L=A1, X=A2, Y=A3, S=T1, T=T2:

    L_τ+2 Q L+L² ≤ S.
    X_τ+3 Q X+2 X²/L ≤ T.
    C=X/L.
    C_τ = (T−C S)/L − 2(Y/L−C²)−Q C.

The viscous difference is nonpositive always; normalization is also
nonpositive while Q>0. More generally R_j=A_(j+1)/A_j has derivative

    (T_(j+1)−R_j T_j)/A_j − 2(A_(j+2)/A_j−R_j²) − Q R_j.

The first term is a shifted, signed nonlinear covariance. Time-integral
sign is not forced by moment log-convexity. Audit S,T,−2Y and the
three ratio terms separately, with positive and negative contributions
and with the shell decomposition already available for N2. N1 was not
saved by shell with all independent pieces needed to resolve the
same shell partition for covariance: only correlations with the
N2 shell terms are shown, not a purported shell covariance budget
or causal inference. **Never add N2 or M3 to G:** they govern X and C,
and adding them to the G ledger would change or double count the balance.

## Scope of closure

The finite kinetic energy clock supplies no bound on signed cumulative
coupled recharge along arbitrarily many records of one unforced ℝ³
solution. The open inequality must come from the PDE and not from
the observed maxima, a chosen coefficient fit, or a terminal record count.
Finite-prefix observations alone do not rule out affordable repeated
records. Tiny signed remainders are particularly sensitive to omitted
terms; do not infer their sign if changing the numerical residual can
reverse it. Preserve all grid/step/tail diagnostics; neither periodic
sign trends nor numerical agreement are universal regularity evidence.
