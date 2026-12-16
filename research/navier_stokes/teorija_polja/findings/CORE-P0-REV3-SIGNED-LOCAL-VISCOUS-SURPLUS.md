# P0 REV3.20 — signed local viscous surplus on final record ascents
2026-12-17 Europe/Zagreb. Prewrite HEAD 5272b35d51f53a2477e82db7f182284218b1f679. Operational support, additive to CORE-P0-REV3-ADAPTIVE-SPECTRAL-SHIFT.md REV3.17–19 (b5ab424e/c6d1ad12); preserves the parallel Gaussian duration e5f81974 and HARMONIC-COST07 6.52R ledger. No claim of bibliographic novelty.

## Exact decomposition
Use precisely the same smooth unforced R3 prefix, frozen cutoffs, mask A, b, shifted high-output test R, ell=b cross curl b, X_b=||curl²b||², Y_b=||curl b||², Y=||curl u||², dmu=nu Y dt, D_n=(n+1)Y_bY, c>0 and V_*=4nu(P-nu X_b)_+/(Y_bY) as REV3.19. In particular P=<R,Pi ell>=<R,ell>, ||R||²<=X_b, ||ell_C||²<=2c D_n, C=A^c. No derivative of masks. This is a pairing with a nonlocal test, not a local pressure or energy balance.

Define the signed local surplus S_A=int_A(R.ell-nu |R|²)dy -nu(X_b-||R||²), retaining the entire remaining viscous stock. Complete the square ONLY on C:
    4nu(P-nu X_b) = 4nu S_A + ||ell_C||² - ||1_C(ell-2nu R)||².
Consequently
    V_* /(n+1) <= [4nu S_A+||ell_C||²]_+/D_n
               <= 4nu (S_A)_+/D_n +2c.
This does not pay any viscosity twice. Unlike the prior half-viscosity Holder cap, the signed A term retains its entire local R dissipation and the leftover stock X_b-||R||². The C square is nonnegative, and can be retained in measured budgets. This is a different localization of the same price, not an additional energy account or guaranteed improvement over all other bounds. Pointwise positive surplus is possible only when R nonzero and ell.R>nu|R|²; perpendicularity between b and omega alone does not ensure this. The positive part is taken AFTER spatial integration and subtraction of the remaining stock, so negative contributions are not discarded prematurely.

## Conditional late-block test
Use the existing REV3.19 necessary lower price liminf sum_(n=L)^(2L-1) int_Jn V_* /(n+1) dmu >= 2nu²(log 2)² at a hypothetical finite first H1 breakdown. Energy losses on these disjoint late blocks tend to zero. Integration of the new upper bound against the SAME dmu gives
    liminf_(L->infty) sum_(n=L)^(2L-1) int_Jn (S_A)_+ /[(n+1)Y_b] dt >= (log 2)²/2.
Strict smaller liminf along any unbounded sequence of completed late blocks suffices for continuation under the inherited hypotheses. Also S_A<=0 on all late ascents suffices. No universal control of this integral established; no implication from Gaussian k or its moment B to the spectral high-output price proved here. The exact square is useful as a signed time diagnostic on the same record blocks. Dimensions: S_A and nu X_b L³/t³, D_n L⁶/t⁴, V_* L^-1, final integrated expression dimensionless. No monotonicity of energy concentration assumed.

## Executed algebra control
12000 deterministic BigInt finite vector arrays (7 cells, 3 components, mixed masks, integer viscosity 1..7, nonnegative extra stock X_b-||R||²). 0 exact identity or upper bound failures, 11916 strict upper comparisons, 81 positive total signed prices. This tests the algebra only, NOT NS states, DNS, N/dt convergence or continuum quadrature. Seed 17, recurrence seed=48271*seed mod 2147483647; per case nu=1+rand()%7, per cell mask rand()%2==0, per component R=rand()%15-7 and ell=rand()%41-20, then extra stock rand()%31. Exact comparisons of 4nu(P-nu X_b), 4nu S_A+||ell_C||²-||1_C(ell-2nu R)||² and positive part bounds.

## Operational ledger
No new runs among latest ten relative to the prior REV3.19/flux-duration checkpoint. Latest lemma 49915322266 job 153839354872, artifacts 17053054923 and 17053476798; log explicitly retains UNKNOWN. Orchestrator 49912588715 jobs 153829537890,153830489183,153830489341 success, 153839314261 skipped; artifacts 17052919887,17052307428,17051893948,17050899484 unchanged. Logs: DB11 specific periodic datum, universal_regularity UNKNOWN; autonomy 42 iterations, zero new admitted cases. NEMESIS 49846683096 job 153594511499, artifact 17023741629 already known. Artifact metadata and log upload digests visible, ZIP payloads not independently downloaded. Read STATUS and HARMONIC-COST07/closure10_checkpoint.json through 6.52R; prior GEOMETRIC23 14/14 and EVENT26 12/12 not new. No new raw-state replay, archive analysis, dispatch or duplicate experiment. No new RAW08 continuum window or energy ledger. R3 OPEN.

Single next priority: on actual resolved final-ascent data, evaluate signed S_A, the C square and full X_b together, including matched N/dt and quadrature error; do not generate additional static proxies without temporal data. This note does not establish a bound on lifetime or refute AB.
