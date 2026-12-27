# CORE four-point mixed interband audit: ownership, migration, actual Duhamel birth/lifetime

**DOKAZANO where labeled; cutoff/unweighting limitation explicit.** This is the ordered audit requested after CORE_ACTUAL_MIXED_INTERBAND_WEIGHTED_VARIATION_ORIENTATION_R3.md (7b482ffabef1997e0c6c71d2536bb54b5df4b0a8) and P4 acceptance (1f0a68805595d2c072f538083bcffe5e31b05e2a). Work throughout on one fixed unforced smooth NS prefix u0,ν,T; no profiles reset, no new energy or viscous reservation.

## 1. Uniform pair sum, off-diagonal factor and exact phase retention [DOKAZANO]

For fixed dyadic P_n forming partition unity, K_n=2^n K0>0, T_n=∂^jP_nω, C_nm=∫T_n·A_a(full ω)T_m, j=1,2. Actual full store is Σ C_nn+2Σ_{n<m} C_nm at smooth endpoints. The off-diagonal factor 2 is mandatory because C_nm=C_mn. Let M running Z maximum, α_n=K_n^−(2j+3), w_nm=α_max(n,m)/M. Then exact weighted signed mixture
`Σ_{n,m} w_nm C_nm=(1/M)Σ_ℓ(α_ℓ−α_ℓ+1)∫(Σ_{n≤ℓ}T_n)·A_a(full ω)(Σ_{m≤ℓ}T_m)`
retains all phases, no orthogonality assumed for A. This is a new nonnegative cumulative-lowpass **weighted** identity, not equality to raw full F_j times one scalar. Endpoint convergence follows from `w_nm |C_nm|≤C (K_min/K_max)^j K_max^-3 √Z_n Z_m/M` and geometric Schur row sum S_γ=1+2/(2^γ−1), γ>0, with Σ Z_n≤C_ov Z. Time derivative absolute sums proved in source archive, Tonelli for nonnegative estimates. Comparable bands finite local multiplicity; widely separated pairs exponentially small in their scale ratio in the *weighted estimate*, not presumed physically decorrelated.

Exact source and derivative signed terms are both receiving nonlinear derivatives, both transport terms, DA[q], Δ paired matrix diffusion, negative coefficient-Hessian term; full orientation matrix uses unfiltered ω. Thus genuine mixed production, phase and pressure not replaced by mere diagonal spectral energy.

## 2. Single aggregate entropy ownership [DOKAZANO]

Convex entropy Φ_a=√(R+a)−√a gives exact one-history budget `∫ν D²Φ_a[∇ω,∇ω] ≤ B_a=Z0/(2√a)+U0/(2ν)`. Matrix Hessian domination in source coefficient `||D²A_a[v,v]||≤(8/√a)D²Φ_a[v,v]` (independent smaller constant also valid).

For all ordered mixed pairs, entropy coefficient summed first:
`Σ w_nm ||T_n||∞||T_m||∞≤(C_j^B)² S_{j+3/2} C_ov Z/M≤(C_j^B)² S_{j+3/2} C_ov.`
Thus the aggregate absolute contribution is bounded by the **single** entropy budget times (8/√a)(C_j^B)² S_{j+3/2} C_ov. It is not a decomposition of D²Φ into uniquely identifiable physical receiver-pair portions; A depends on all frequencies and no such unique local assignment is asserted. This is an upper bound on the actual total paired contractions, using their summed coefficient. If this bound is used in wider bookkeeping, allocate this aggregate once, not as one independently spendable positive square per pair. J_E/A and ¾D3 have not been additionally used.

## 3. Actual migration and separation of old storage from genuinely new forcing [DOKAZANO identities, weighted bounds]

### 3.1 Moving receiver definition vs physical time derivative

If physical activity moves between fixed bands, no mathematical cutoff jumps: actual T_n evolve by full projected PDE and all pairs above account for them. If a separate diagnostic changes which fixed band is selected, a switch changes what already-existing storage is being read, not a physical derivative of the fluid. One cannot count that jump as new curvature production.

More generally choose a time-dependent smooth dyadic family P_n(t) with common selector K(t)>0 AC, K_n(t)=2^n K(t), partition unity at every time. For each receiver exact
`T_n′=Q_n−ν L T_n+R_n^{cut},quad Q_n=∂^j P_n curl N,quad R_n^{cut}=∂^j dot P_n ω.`
Q_n is **actual nonlinear creation/transport forcing** from all modes; −νLT_n physical diffusion. R_cut is relabeling/migration of already-present modes caused solely by the moving receiver definition. No time-varying P assumed in original fixed-band proof; here included explicitly. In total unweighted full quadratic derivative all cutoff terms cancel identically:
`Σ_{n,m} [<T_m,A R_n^{cut}>+<T_n,A R_m^{cut}>]
=2<Σ T_m,A ΣR_n^{cut}>=0`
because Σ dot P_n=0. On smooth prefixes justify by smooth partition telescopes and H^m convergence, or finite partial sums and terminal cutoff then limit. This is an exact algebraic cancellation, not a statement that actual spectral migration flux Q_n vanishes. For weighted sum different receiver weights prevent that total cancellation; retaining actual R_cut mandatory.

For smooth dyadic radial multiplier family, (||R_n^{cut}||₂≤C_j ||ξ·∇φ_n||∞, |K′|/K ,K_n^j √{widetilde Z_n}), where enlarged derivative supports have bounded overlap and Σ widetilde Z_n≤C Z. In weighted mixed sum n≤m,
`w_nm ||T_m||₂||R_n^{cut}||₂≤C (K_n/K_m)^j K_m^-3 |K′|/K ·√(Z_m widetilde Z_n)/M.`
Schur sum ≤C |K′|/K⁴, and symmetrical receiver term analogous. Weight variation of w_nm=1/[M K_max^(2j+3)] gives actual additional cost bounded using U_n as in fixed proof:
`Σ |w_nm′ C_nm|≤C U0 [M′/(M²K)+(2j+3)|K′|/(M K²)].`
For a chosen nondecreasing allocation cutoff K≥K0 (or one satisfying the explicit TV integrals), these history costs finite. If physical activity migrates nonmonotonically, cannot silently assign that property to K; retain `∫|K′|/K⁴` and `∫|K′|/(M K²)`. Sign of physical Q_n not assumed. Choose fixed bands if one needs no cutoff reentry bookkeeping at all.

### 3.2 Genuine birth after decay: exact Duhamel and orientation changes

For a fixed receiving band n, and any actual earlier s≤t on one same trajectory,
`T_n(t)=G_{n,s}(t)+H_{n,s}(t),quad
G_{n,s}=e^{−ν L(t−s)}T_n(s),quad
H_{n,s}=∫_s^t e^{−ν L(t−r)}Q_n(r)dr.`
G is inherited storage transported through linear viscous semigroup from actual earlier field; H is new nonlinear modal content after s, including actual pressure-projected phase interactions. This identity does not assert G is independent of Q, and H carries signed vector phases (may reinforce or cancel inherited field). For pair n,m the exact spatial storage at t is the four signed terms
`C_nm(t)=<G_n,A(t)G_m>+<G_n,A(t)H_m>+<H_n,A(t)G_m>+<H_n,A(t)H_m>.`
A(t) is still full actual orientation. Therefore even inherited/inherited storage can change through actual orientation migration (the DA/Hessian material law governs that), not new modal birth. The mixed G,H terms are interference, not a new independent square. No replacing H by absolute amplitude before this signed identity.

This holds for arbitrary s, including short, long, overlapping reactivation intervals. If windows use distinct starting s, their H terms overlap in past forcing; summing their squared or absolute values as independent new births double counts. Use actual Q_n time-integral or derivative positive-variation measure once. Across bands the mixed weighted pair TV proof sums with bounded overlap/geometric kernel, independent of how activity windows overlap. Within one band/pair, genuine raw increments [l,r] have weight lower `w_nm(r)[C_nm(r)−C_nm(l)]_+≤∫_l^r w_nm(C_nm′)_+` when w nonincreasing; selected overlapping intervals must charge union/new increments once.

## 4. Birth/lifetime/decay/refill: unweighting attack and honest obstruction

For true high dyadic bands n≥1, support |k|≥K_n/2 gives exact viscous lifetime factor `||e^{−νLτ}P_n||₂→₂≤e^{−ν K_n²τ/4}`. Define single past-forcing envelope on that fixed history
`h_n(t)=∫_0^t e^{−ν K_n²(t−r)/4} ||Q_n(r)||₂ dr.`
Then for **every** s≤t, ||H_{n,s}(t)||₂≤h_n(t); no sum over possible refill windows. Fubini gives `∫_0^t h_n≤4/(ν K_n²)∫_0^t ||Q_n||₂`, and sup h_n≤∫||Q_n||. Moreover Young convolution L¹_t→L²_t yields
`||h_n||_{L²(0,t)}≤√2/(√ν K_n) ||Q_n||_{L¹(0,t)}.`
No lifetime lower bound assumed; this is only true viscous upper decay of inherited/new contributions while subsequent Q_n may regenerate continuously.

Actual N global obeys ||N||Ḣ^-1≤C U^.25 Z^.75 and hence ∫||N||Ḣ^-1 finite on same finite history. Since ||Q_n||₂≤(2K_n)^(j+1)||P_n N||₂, any fixed θ>0 yields
`Σ_{n≥1} K_n^-(j+2+θ) ∫||Q_n||₂ ≤ C (Σ K_n^-2θ)^1/2 ∫||N||Ḣ^-1 <∞.`
This is true nonlinear birth budget with a summable scale weight. Its proof uses actual all-time source, no count of windows, and finite spectral overlap. Combining with lifetime gives
`Σ K_n^-(j+θ) ν∫h_n ≤C finite,quad
sup_t Σ K_n^-(j+2+θ)h_n(t)≤C finite.`
Thus fresh content across all high bands is controllable even if one selects arbitrary earlier decay times, but only with explicit scale weights. An analogous weighted interference bound follows directly from pair lifetime:
`∫ h_n h_m ≤2/(ν K_n K_m)||Q_n||_{L¹}||Q_m||_{L¹}.`
For 0<θ≤1/2, multiplying by max-scale pair α_max=K_max^-(2j+3) yields after expressing each source in γ_n=K_n^-(j+2+θ) weights a coefficient, for n≤m,
`K_m^-(2j+3)/(K_n K_m γ_n γ_m) = (K_n/K_m)^(j+1+θ) K_m^(-1+2θ),`
uniform bounded for K_n,K_m≥K0. Hence total weighted new/new absolute time interference (also with full A(t) operator≤1 and any start times) finite, by square of the weighted source L¹ sum. This is a true fixed-history weighted lifetime/overlap estimate, not individual impulses treated as independent. It is not the signed full C_nm′ closure; existing G and coefficient changes retain exact ownership above.

**Where unweighting fails:** In actual Q_n the derivative multiplier K_n^(j+1) is present. Original energy only provides N in L¹_t Ḣ^-1 (indeed L^{4/3}_t), not positive high-order norms. Even gaining K_n^-2 in a lifetime L¹ estimate leaves K_n^(j−1) ||P_n N||, and summing raw high bands cannot follow from Ḣ^-1 data. For new/new L² lifetime the same issue persists in quadratic cross weights. Real incoming nonlinear forcing can arrive repeatedly before prior heat decay is complete; no lower lifetime or compulsory phase return follows from the semigroup. Existing G terms and full A modulation can also generate signed geometric change without a new Q packet, so pricing only new births cannot control whole F_j. No proof available that actual nonlinear high-source orientation compatibility adds the missing scale decay through arbitrary repeats of this one fixed fluid. Removing weights would require new proved cancellation/feedback, not re-labeling this open inequality or assuming smooth high norms. The current proof gives exact weighted birth and variation summability, not the unweighted raw critical orientation source.

## P4 adversarial acceptance (separate verified mapping)

See 1f0a68805595d2c072f538083bcffe5e31b05e2a. Actual first100 strict low receiving scalar energy positive 100/100, low-mediated high **spectral** curvature positive 99/100; unique undecided index0 [0,1/10000], not negative (initial high empty gives zero at closed endpoint, strict sign count makes first interval necessarily unresolved). Actual physical projected F2 nonlinear contraction equals twice spectral term minus twice signed longitudinal quotient, plus other full matrix/migration terms in complete F2′. Distinct signs cannot be equated. Certified actual finite-prefix H3 and integrated H4 (not assumed future pointwise H4) give conservative ±792 integrated bound for target quotient; sign unresolved. This audit is structural/rigorous bound, not a new projected-sign numerical test.

## Final status

Points 1–3 exact and proven, including weighted summability/explicit migration and physical birth separation. Point 4 weighted lifetime/forcing proven, **unweighting OPEN**. No duplicate dissipation, no J_E/A or ¾D3 change, no infinite fixed-data constructed counterexample, no global regularity claim.
