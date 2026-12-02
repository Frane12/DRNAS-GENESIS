# GRAND-02 — multiscale vorticity feedback

Follow-up to issue #153 and GRAND-01 #155. The first experiment rejected all 64 fixed low-order corrections at its finite training threshold. This module tests a genuinely different class: palinstrophy, spectral shape, and signed transfer. It is an initial-field experiment, not a time-evolution proof. It starts from integrated ORCH24 and preserves the existing autonomous controller and schedule.

## Exact equations and candidate class

For smooth decaying incompressible unforced solutions on R³, write

- E = ||u||₂²/2, Z = ||ω||₂²/2, D = ||∇ω||₂², W = ||Δω||₂²;
- P = ∫ ω·(ω·∇)u;
- N = -2∫ Δω·[(ω·∇)u - (u·∇)ω].

Then E' = -2νZ, Z' = P - νD, and D' = N - 2νW. The vorticity equation removes the pressure gradient exactly, but this does not bound the nonlocal strain or pressure Hessian. The worker independently reconstructs N from the differentiated vorticity equation and W from the sum of squared Hessian entries. These integrations by parts hold for the compact C³ test fields in the relevant Sobolev spaces; application to smooth initial data follows by smooth approximation in H³, subject to independent review.

Fix E* = E(u₀)>0, Z*=ν⁴/E*, D*=ν⁸/E*³. Test

    V = log(1+Z/Z*) + a log(1+D/D*) + b log(ED/(2Z²)) + c E/E*

for nonnegative coefficients. Integration by parts and Cauchy–Schwarz give ED≥2Z², so each correction is nonnegative on nonzero sufficiently regular finite-energy fields. If V'≤AZ were proved along every existing smooth interval, with finite A≥0 depending on the initial datum and ν, the same energy-clock continuation implication as GRAND-01 would apply. This is a sufficient conditional implication, not an established bound.

## New obstruction and finite experiment

At ν=1, use the exact compact solenoidal ORCH15 field v. Two profiles have exactly the same energy: v itself, and four disjoint translated copies of amplitude v/2 at scales 1,1,2,2 (concentration u_q=q³u(q²x)). Their local initial budgets add, and the worker checks the rational determinant of the two vectors (P/Z,N/D). Nonzero determinant establishes that their normalized signed transfers are linearly independent. Reversing the velocity reverses P and N, but not E,Z,D,W. At concentration q, the six budgets scale as (1,q⁴,q⁹,q⁸,q¹³,q¹²). No later-time disjointness is assumed.

Use the dimensionless score (E*/ν)V'/Z at time zero. With viscosity one, the leading term at sign s=±1 and fixed energy is s q L, where

    L=(E/Z)[(1-2b) P/Z + (a+b) N/D]

and the unscaled budgets in this expression refer to the profile. A direct rational remainder estimate gives score ≥ s q L - K for all integer q≥1, with

    K=(E/Z)[ |1-2b| D/Z + 2(a+b) W/D
             + (Z*/Z)(|P|/Z + D/Z)
             + a(D*/D)(|N|/D + 2W/D) ] + 2(b+c).

If the two leading terms both vanished, the rank condition would force b=1/2 and a=-1/2, incompatible with a≥0. Thus for any fixed nonnegative coefficients at that energy, an appropriately signed profile yields an unbounded positive initial score under concentration. This argument targets coefficients and A fixed by energy and viscosity, not arbitrary dependence on the full initial datum or other norms. It is not a blow-up construction. Strict violations can be transferred to smooth compact fields by symmetric mollification and energy normalization, with review of continuity of all moments. The analytic argument is separate from the finite native certificates.

The finite catalog contains 64 coefficient triples from {0,1/2,1,2}³, 20 training cases, 8 fixed holdouts, and 4 stress cases. The stress scale is selected after freezing the baseline training budget using the explicit remainder bound, so it is adversarial, not blind. Each score is reconstructed by an independent chain-rule expression; every case is replayed by scaling its constituents independently. Native CORE selects training candidates, verifies a finite optimum, checks absence of a better finite candidate, and refutes the remaining catalog at the stress scale. Six tamper controls reject changed domain, sign, moment, coefficients, scores or verdict. All receipts are bound to the archived catalog and exact source.

No CDCL fallback, extra schedule, theorem-memory promotion or assumption of convergence. Pressure-Hessian estimates, time-integrated signed-transfer control and datum-dependent bounds remain open. The expected rank and catalog outcomes require actual CI and independent analytic review. Global regularity UNKNOWN.
