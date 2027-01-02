# K5: signed pressure cohorts across consecutive enstrophy records

**FIZIKA FIRST. Global regularity OPEN. ¾D₃ untouched.** Starting point main 64ef24158448d9f2cf2a51db90180dadd1444bda. We carry the chronological source accounting from the decaying tube into the growing K5 opt09 full periodic NS experiment. The initial velocity, viscosity and material labels are not reset, reoptimized or resampled on a record.

## CORE — exact signed source history by birth interval and location (PASS)

Let q=|S|²−|ω|²/2, T=∇²(−Δ)⁻¹, and H=Tq. Along a smooth NS prefix with the integrability assumed in the previous report,

(∂t+u·∇−νΔ)q = f −2S:Tq,
f=−2tr(S³)−(3/2)ωᵀSω−2ν|∇S|²+ν|∇ω|².

Write U(t,s) for the propagator with generator L(t)=−u·∇+νΔ−2S:T. For a single fluid and material partition μ_i(t), define birth cohorts of the pressure source:

M_{−1,i}(t)=U(t,0)[μ_i(0)q(0)]
M_{j,i}(t)=∫_{I_j∩[0,t]} U(t,s)[μ_i(s)f(s)] ds,

where I_j=[t_j,t_{j+1}) are consecutive first hitting intervals for Z(t_j)=2^jZ(0), assuming such hitting times exist before loss of smoothness. The initial interval begins at t_0=0. For every time t, q(t)=Σ_{j,i}M_{j,i}(t). A term born in a zone can spread or be transformed in all three zones by actual transport/diffusion/feedback. Its label records where it was injected, not where it resides later. It is not a counterfactual simulation.

At the end of I_j, write F_{ji}=M_{ji}(t_{j+1}). Then M_{ji}(t)=U(t,t_{j+1})F_{ji} for t≥t_{j+1}. Only *injection* switches to the next cohort; physical velocity and every earlier cohort are continued from the exact prior state. This is the finite-prefix identity behind the reuse ledger.

For each receiver r, let J_r(g)=−∫μ_r sym(ω⊗(Tg)ω) dx, a symmetric matrix; for any unit e, eᵀJ_r(g)e is the pressure term of the material Gram curvature in that fixed direction. Its trace is the pressure term in D_tP, P=ωᵀSω. Cross terms are retained and signed. The pressure term is not kinetic energy work. The complete B′ has acceleration-square, viscous and full pressure terms (and finite-grid projection error). Degenerate eigenvalues require whole-cluster projection rather than arbitrary eigenvector derivatives.

For a record I_k define a dimensionless integrated contribution
A_{k←j,i,r}=τ_k/Z_k ∫_{I_k}J_r(M_{j,i}(t))dt, τ_k=|I_k|, Z_k=Z(t_k).
The integral can also be reported in raw units. This multiplier is a fixed record scale; **not** an additional energy or log2 identity. All old and new cohorts sum once to the full signed matrix on the same interval. The fixed-direction extrema are the eigenvalues of the integrated matrix, not the sum of its instantaneous maxima. For a moving material eigenframe test e(t), use the same test for every pressure contribution. When studying ordinary eigenvalue curvature rather than fixed-direction curvature, add the eigenframe mixing term exactly once from the complete B, not one term per cohort.

## GENESIS — sum future returns in one adjoint, not as independent energy purchases

For finitely many records and a prescribed receiver test D_k(t), scalar weights c_k(t), let the combined downstream source for an adjoint be
l(t)=−Σ_{k,r}1_{I_k}(t)c_k(t)T*(μ_r sym((D_kω)⊗ω)).
Solve −ψ_t=L*(t)ψ+l, ψ(T)=0. L*φ=u·∇φ+νΔφ−2T*(Sφ). For every completed birth interval,
Σ_{k>j,r}∫_{I_k} c_k D_k:J_r(M_{ji}) dt = ⟨ψ(t_{j+1}),F_{ji}⟩,
with l restricted to the downstream receiver set. Including same-interval responses uses ∫_{I_j}⟨ψ(s),μ_i f(s)⟩ds and the corresponding l on I_j. This is the exact way to count the same earlier source in all future responses without charging its physical production repeatedly. The future response can be constructive or destructive; no automatic sign.

From the previous report, ||U(t,s)||₂→₂ ≤ exp(2 sqrt(2/3)∫_s^t||S||_{∞,F}). Thus simple bounds on old-source reuse require a strain-time bound, not merely finite kinetic energy. The cumulative signed adjoint action is a candidate target but the universal estimate remains OPEN. This identity does not assert that a singular continuation exists or is impossible.

## NEMESIS numerical design

Use the original optimized opt09 trigonometric Fourier coefficients (seed9, K5, E0=.5, Z0≈4.89255963), ν=1e−4, integer 2/3 Fourier cutoff, unforced full periodic velocity with RK4. Each record crossing is located within the accepted time step by bisection on the velocity-only RK4 map. Reject the trial step and advance the coupled diagnostics and same material tracers with the shortened step; no reset at the record. At the first event append 3 zero-valued diagnostic cohorts, with all earlier cohorts retained. This changes neither velocity nor earlier source history.

Soft source labels use μ_A=.8 exp(−r/.17), μ_B=.8 exp(−r/.72)−μ_A, μ_C=1−.8 exp(−r/.72), r=Σ_k[1−cos(x_k−center_k)], center from original opt09 marker. Labels are semi-Lagrangian transported by the same velocity stages, bounded/renormalized, and volume drift and clipping are reported. Independently track original 7168 Sobol material markers and stratified volume weights (same labels as earlier K5 N160 audit), with cubic interpolation of actual field, full G/B/intensity/angular and pressure tensor on the same receiver labels. Soft source and sharp receiver partitions are deliberately distinguished. Cubic interpolation and unresolved fine structures impose REFINE.

The finite scalar diagnostic q_N=P_N tr(A²) uses exact Galerkin source f_N=∂t q_N−L_N q_N (actual projected velocity RHS), split by soft source labels before projection. All nine cohorts are propagated with the same L_N. f_N−P_N f quantifies discrepancy from physical continuum q-source law. A tiny q reconstruction error certifies the discrete ledger, not the continuum projection or material quadrature.

For full material curvature on refined controls use b=D_t²ω from actual u_t,u_tt and all advection terms, then B′=⟨aaᵀ+sym(ωbᵀ)⟩. Separate −sym(ω⊗Hω), physical ν[(ΔS)ω+SΔω+D_tΔω], and remaining projected/interpolation defect. This is not a new dissipation. Trace and off-diagonal entries are included. Intensity I=⟨αωωᵀ⟩ with α=(ω·D_tω)/|ω|², angular O=B−I, tr O=0; at ω=0 products vanish without dividing. For simple eigenvalues, g'_i=e_iᵀBe_i; all g'_i negative is not equivalent to B negative semidefinite; three negative Cartesian diagonals do not exclude an oblique positive direction.

## Results — four complete paths, two actual global Z doublings each

Initial global Z=4.89255963; targets 9.78511926 and 19.57023852. Original sharp A marker quadrature gives initial Z_A≈1.0898. The table reports trace of the pressure term of material Gram curvature / D_tP on the old sharp A receiver. All values are per-volume, not kinetic pressure work. Old = source present at t=0; F1 and F2 = cohorts injected during records 1 and 2, respectively. Their source labels are retained by age and A/B/C; table aggregates source zones only for readability.

| mesh / dt | t1 | t2 | A pressure at t1: old, F1, total | A pressure at t2: old, F1, F2, total |
|---|---:|---:|---|---|
|32³/.01|.260915|.585550|−221.469, +232.331, +10.862|+27.158, −64.484, +34.906, −2.421|
|48³/.01|.254502|.527623|−221.016, +232.584, +11.568|−30.681, −22.502, +55.719, +2.537|
|48³/.005|.254502|.527622|−221.014, +232.581, +11.568|−30.682, −22.500, +55.719, +2.537|
|64³/.01|.253653|.509489|−214.549, +226.805, +12.256|−40.508, −1.709, +43.211, +.994|

The 32³ late sign is not spatially reliable (tail .765); do not suppress this adversarial coarse result. At 48³ and 64³ the *instantaneous* second-record response from the first record's source eventually becomes negative, although it was positive at the first event; new source contribution positive and dominant. 64³ total old A-zone enstrophy at the events decreases 1.0898 → .3913 → .2001, while total Z quadruples and E falls .5 → .4989292. At the second event, local trace B on A is slightly positive at 64³ but negative on 48³; the exact onset of overall core recovery is REFINE. This distinction matters: A is not indefinitely monotone.

**Signed cumulative action (trapezoid, A receiver):**

| mesh / dt | first record old / F1 / total | second record old / F1 / F2 / total |
|---|---|---|
|32³/.01|−74.2171 / +57.6056 / −16.6116|−20.7090 / +4.7949 / +16.3141 / +.4001|
|48³/.01|−71.2388 / +54.7949 / −16.4439|−30.2800 / +19.6051 / +11.6082 / +.9333|
|48³/.005|−71.2382 / +54.7943 / −16.4439|−30.2798 / +19.6049 / +11.6083 / +.9333|
|64³/.01|−70.7354 / +54.3221 / −16.4133|−26.8236 / +19.4807 / +8.2533 / +.9103|

At 64³ the same first-interval cohort supplies +19.4807 during interval 2, despite its negative endpoint contribution −1.7087. Simpson gives −16.5422 and +.9033 for the two full signed totals; same signs. On the first record 48³ dt/2 integrated full pressure matrix eigenvalues (−15.51986,−.47399,−.45008) are all negative. On record 2 they are (−.05799,−.04735,+1.03867), hence a positive cumulative trace is not a uniformly positive response in all directions. The first cycle had net pressure braking, the second partial recovery did not repay it. No statement about infinitely many cycles follows.

**Three-axis mechanism:** at t=.475 the same A particle set:
| control | smallest two g′ | intensity | rotation of vorticity | total pressure part of B′ |
|---|---|---|---|---|
|48³ dt/2|+.03192,+.09863|−.00616,−.00356|+.03808,+.10218|−.22584,−.31751|
|64³|+.02671,+.02683|−.00455,−.00574|+.03126,+.03258|−.12224,−.11777|

64³ pressure curvature on these two directions split by age: old (−.58865,−.59863), F1 (+.35872,+.31956), F2 (+.10769,+.16131). Total remains negative. All three sampled Cartesian slopes are negative at .425,.450,.475 on 48³, 48³ half and 64³, and both smaller principal slopes are positive. Exact decomposition B=I+O demonstrates positive angular contribution outweighs negative intensity at .475 on these controls. This does **not** show angular motion is a separate energy source or that pressure directly causes every rotation. The complete B′ has acceleration, viscous and full projected contributions; the latter is large (64³ at .475 projection matrix norm 12.26 vs full B′ norm 2.74), so no continuum curvature convergence claim.

**Checks and remaining work:** all four runs complete with 97 sampled nodes overall; max relative q reconstruction 5.44e−5 on 64³ (.01), 2.39e−6 on 48³ (.005). Material receiver tensor closure max .01192 absolute on large pressure terms; 48³ half .000977. max trace O ≈1.1e−13. Soft material μ sums to one, drift <6.7e−5 absolute volume fraction; 64³ drift <3.9e−6. Sharp particle total-Z discrepancies up to .286 on 64³; interpolation and marker quadrature REFINE. 48³ event timings agree within 4.7e−7 with dt/2. Late outer two-thirds-cutoff D-tail .765 → .620 → .525; remains high. This is a conservative tail definition max|k_i|≥2K/3, not the previous .8K tail. Independent velocity-only replay with padding M≥4K+1 eliminates cubic alias in the continuum q source comparison, yielding 48³/half relative physical-source projection discrepancy .1314 at t1 and .3081 at t2; 64³ .0648 at t1, .1967 at .475, and .2407 at t2. The unpadded discrepancy logged by the main run includes cubic alias, separately checked here. These are large late errors; finite-grid sign comparison PASS, physical quantitative amplitude and 64³ dt/2 REFINE. No universal bound for the old-cohort signed action, no global proof.

Reproduce: `python k5_history.py 48 .005 k48half.json` (original opt09 and label NPZ included in archive under nemesis_refine/). `python padded_forcing_audit.py k48half.json audit48half.json`, `python summarize_k5.py`, `python plot_k5.py`. Earlier two runs used the identical evolution prior to adding the optional full B′ diagnostic fields; raw logs retained. All figures/ledger are based on actual finite periodic Galerkin paths, not R³ data.
