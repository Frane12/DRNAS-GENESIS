# Full retained mixed-viscous audit and extreme low-viscosity feedback
24 Dec 2026. **Exact alias/algebra and full retained periodic Fourier diagnostics; no general continuum regularity claim.** Prior continuum work remains on R³.

## Exact absence of aliasing in this mixed-viscosity reconstruction
The existing actual Galerkin sphere is |k|≤K (K=63 for N192, K=73 for N224). Each original gradient, Laplacian or Fourier projection has this same support. Any product of two fields has each coordinate frequency in [−2K,2K]. A padded even grid n>4K thus contains all quadratic output modes without Nyquist collision. Pressure inverse Laplacian and the traceless projection are linear diagonal multipliers and introduce no additional modes. Products used to form B⁰, K⁰, A⁰, M_B and the pure heat tangent are quadratic in the original velocity (with derivatives). Domain integrated norms or pairings of two quadratic fields are degree-four products with each coordinate frequency bounded by 4K. On an n³ grid, nonzero aliases of the zero mode have coordinate magnitude at least n; n>4K excludes all. Hence every such integral is exact in finite Fourier algebra (evaluated floating point).

- N192: cutoff63, quadratic bandwidth126, quartic zero-mode bandwidth252, grid256>252.
- N224: cutoff73, quadratic bandwidth146, quartic zero-mode bandwidth292, grid294>292.
No further diagnostic cutoff. This proves anti-aliasing for the full **retained-field mixed/heat reconstruction**, not that the truncated dynamical trajectory certifies all continuum modes. Quintic nonlinear tangent integrals require stronger padding n>5K, so the complete-stream audit uses exact endpoint F₀ and signed viscosity integral for cumulative nonlinear power; selected filtered tangent diagnostics remain separate. No claim that a 256³ pad suffices for arbitrary higher-order nonlinear material derivatives.

## Independent exact streaming reconstruction
For full projected velocity field evaluate G=∇u, S, q=tr G², L=tr(G ΔG), ss=|S|² and g=2(ss−q). K⁰=ℒ q, A⁰=(S²)⁰, B⁰=K⁰+A⁰. All contractions follow from actual padded polynomial field. Let h=Σ_l tr[(∂_l G)²] and b_A=ℒ*A⁰. Product rules:
```
h=Δq/2−L,
Σ_l ((∂_l S)²)⁰=ΔA⁰/2−{S,ΔS}⁰/2.
```
Hence the necessary pairings are exactly
```
∫q h=−||∇q||²/2−∫qL,
∫b_A h=−⟨∇b_A,∇q⟩/2−∫b_A L,
∫A⁰:Σ_l(∂_l S)²=−||∇A⁰||²/2−⟨A⁰,{S,ΔS}⟩/2,
∫K⁰:Σ_l(∂_l S)²=−⟨∇K⁰,∇A⁰⟩/2−⟨K⁰,{S,ΔS}⟩/2.
```
Independent pure heat tangent q_t^ν=2ν L, (A⁰)_t^ν=ν{S,ΔS}⁰ gives
```
(F₀′)_ν = 2ν∫ (ℒ*B⁰)L +ν⟨B⁰,{S,ΔS}⟩ = −d+m.
```
This verifies m from the separate four pairings without using the same product-rule algebra as the tangent. The fast streaming code keeps all generated quadratic modes, evaluates each pairwise contraction, and checks gradient cross identity, pressure norm identity, heat tangent and the remaining debit decomposition r=3d/4−m to roundoff. Same saved field K29 result independently agrees with the prior direct heavier derivative audit. No omitted pressure projection.

For each consecutive stored accepted output interval [a,b] we measure raw endpoints F₀ and actual signed d,m at samples:
```
∫_a^b N  = F₀(b)−F₀(a)+∫_a^b(d−m),
∫_a^b (N−d/4) = F₀(b)−F₀(a)+∫_a^b r.
```
These are exact time identities; the archived integrals of sampled d,m,r use trapezoids and are **numerical quadrature**, not exact time certification. No invented full RK-step states, and no counting the coarse prefix and refined overlapping replay twice. The single composite curve uses N192 only up to the actual t=.06645 shared anchor, then the N224 accepted path. Matched local dt/2 and space controls assessed separately. All saved unique output fields in the current continuation plus stored local controls are inspected. No complete H or F₀ YOYO cycle observed in this extreme prefix; the separate CORE witness did have a complete pressure-variance discharge/refill but not a total-stock cycle.

## Geometric (viscosity-independent) mechanism and critical scaling obstacle
The previously exact T′=−||S K||²+||Ω K||²−∫tr K³+ν∫ΔS:K²+∫(SK+KS):D_t K gives nonviscous geometric compression/rotation and material pressure terms; no fixed sign. Joint B⁰ gradient differentiation preserves its actual production and compression transport; see NONLINEAR-STORAGE-GRADIENT-SPLIT.md. The positive gradient lower cost is rigorous on ℝ³, but does not imply monotone G_B when both F₀ and Z grow. The mathematical record denominator is never called a physical brake.

On actual pressure-positive states, preexisting rigorous bound of all nonviscous pairing
```
|N_nonvisc|≤C√G_B Z^(1/6) F₀^(2/3)
```
and universal G_B≥cF₀^(5/3)/Z^(4/3), yield the ratio inequality
```
νG_B/|N_nonvisc| ≥ cν (F₀/Z⁵)^(1/6)
```
when the denominator is nonzero (use V₄≤48F₀ exactly from P′_p>0). This does NOT account for the separate signed mixed viscosity, and is not a universal bound of dominance. It identifies exactly why a critical concentration law can keep the norm estimates on the same scale: the already-proven full Fourier tail with B_freq=B₀+ν^(−2)M gives ||∇²u||²≤CM B_freq², and interpolation yields F₀≤CM² B_freq³. On advancing records Z=M this is O(M⁵) with constants depending on initial norms/ν. Hence the lower ratio need not grow without bound in hypothetical infinite record growth. At fixed physical Z, the superlinear sink outgrows the nonviscous power bound, yet the moving critical scaling permits the two to remain comparable. This is the exact mathematical obstacle to promoting the observed relative strengthening into universal self-braking. The previously proved energetic cost for linear causal pressure exposure X_n and weighted heat gives real cumulative lower cost; its record M_n factors and the remaining signed nonlinear/mixed source still obstruct O(1+L²). No double counting or replacement of open lemma.

## Exhaustive accepted-field result (all 21 stored outputs)
Full mixed audit finished, 13 primary N192, 3 matched local N192 half, 3 N224 from near-gate common state and 2 N224 forward outputs, all at full native cutoff (K63 or K73, Dretained=1 to roundoff). No unobserved RK4 intermediate states fabricated. The independent heat tangent residual was at roundoff on every field. The local same-field K29 cross-check independently matches the full-stream algorithm when both use the same cut/grid, but the main table has no additional diagnostic cut.

The exact endpoint/trapezoidal signed integration in full_mixed_integration.json uses one nonoverlapping refined prefix: N192 up to .06645, then N224 through .06723 and .06765; all local test overlaps are excluded. At t=.06045 → .06765:
- F₀ grows by +124036.9901215, Q_p falls by −873.1617706.
- G_B grows ×1.929036447.
- Positive retained debit r=3d/4−m grows ×2.062884047 (0.682157772→1.407212385), and the signed mixed m is negative at all 21 stored outputs of this extreme.
- The average actual source after allocating d/4, measured by ΔF₀+∫r on each observed interval, grows ×1.565946329 between first and last interval. Ratio of the interval average r to that source is 5.1338741e−8 → 6.4263788e−8. Negative reaction grows faster **relatively in the measured prefix**, but is still tiny absolutely. The sampled ratio does not imply a future dominating crossing or prove full cycle behavior.
- At the same t=.06723, N192 vs matched h/2 relative F₀ ≤2.38e−14, gradient ≤5.04e−14, r≤6.10e−14; N192h/2 vs N224 relative F₀ ≤1.772e−6, gradient≤2.254e−5, r≤3.080e−5. (Maxima at common timestamps; more derivative-sensitive than H.) Time quadrature is over actual saved outputs, not interval-certified.

Separate actual CORE finite-rational gradient tests: 36 native no-CDCL queries, 26 SAT models and 10 precisely finite UNSAT DRUP, all independent direct rational Fourier/clauses audited. Exact actual seed0 CORE model amplitude (1,1,−1,−1,1,−1), code/polarizations in DRNAS-JOINT-GRADIENT-EXACT-SAT.zip, gives
```
H=6−420ν,
F₀′=82979/45−(512117/15)ν,
G_B′/2=−31141/6−(810103/6)ν,
T′=−3168154408/10725−(38320/3)ν.
```
Thus strict H>0,F₀′>0,G_B′<0 and T′<0 for every 0≤ν<1/70 on the same smooth periodic field (including arbitrarily small positive ν, plus Euler control). Strict signs persist for some actual smooth short interval by continuity, without a quantified lifetime. Universal instantaneous monotonic gradient feedback is false; the coercive lower envelope and observed extreme relative strengthening remain valid, and the intended cumulative ℝ³ claim is not disproved or proved. A full total F₀/H YOYO cycle has not yet been observed in the extreme trajectory.
