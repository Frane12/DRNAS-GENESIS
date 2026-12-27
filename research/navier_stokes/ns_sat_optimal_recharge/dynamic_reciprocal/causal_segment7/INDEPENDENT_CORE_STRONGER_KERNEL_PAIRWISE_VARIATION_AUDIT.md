# Independent CORE audit of strengthened common kernel and pairwise min-weight variation

Audit GENESIS archive 2e7ff1394684cc69ebb773cd0ec6a900b8ad745a, EXACT_ALL_DYADIC_ORIENTATION_KERNEL_AND_SIGNED_HEAT_OVERLAP_BRIDGE.md, alongside CORE original mixed pair estimate and four-point scope 7b482ffabef1997e0c6c71d2536bb54b5df4b0a8, 508f34822fda08cffa7ef254603f97e38d997c84. **Main weighted kernel valid; stronger actual pairwise TV with the min-weight also valid.** The entropy budget is one shared upper bound, not a second independently spendable square.

## 1. Min kernel identity, positivity, convergence

GENESIS chooses disjoint sharp dyadic P_n with K_n=2^n K0 and bottom shell includes all |k|≤K0 (arbitrarily small k). Let E_n^*=min(M,U0 K_n²), d=2j+3, w_n=1/(E_n^* K_n^d). For every time E_n^* nondecreasing in n, w_n decreases to zero. Therefore w_max(n,m)=Σ_{ℓ≥max}(w_ℓ−w_ℓ+1). The exact full A_a(full ω) mixed pairs C_nm, with 2 for n<m, give
`Σ_{n,m} w_max C_nm=Σ_ℓ (w_ℓ−w_ℓ+1) B_ℓ≥0`
where B_ℓ=full-orientation square of cumulative lowpass T_{≤ℓ}.

For n≤m and r=K_n/K_m, in M branch endpoint absolute paired contribution ≤C K_m^-3 r^j √Z_n Z_m/M, in U0K_m² branch ≤C K_m^-3 r^(j+1) √U_n U_m/U0. Geometric Schur and finite overlap give absolute convergence, even bottom shell; proof uses only upper-frequency Bernstein, no minimum wave number. Thus endpoint equality and passage to infinite sum legitimate, no assumed conditional phase cancellation. The weighted mixture is not the raw F_j; signed cross entries preserved, positive mixture kernel only at defined weights.

## 2. Aggregate cumulative-lowpass estimate verification

For T=∂^jP_{≤n}ω, E_n=min(Z,K_n²U)≤E_n^*. The two Fourier source bounds used by GENESIS are valid:
- u×ω representation gives |Nhat|≤C√UZ, hence ||T_t,nonlinear||₂≤C K_n^(j+5/2)√UZ (curl adds one degree, 3D ball volume contributes 3/2);
- velocity stress gives |Nhat|≤C |k| U, hence ≤C K_n^(j+7/2)U.
Their minimum is C K_n^(j+5/2)√(U E_n), exactly as source. Combined with ||T||₂≤C K_n^j√E_n, weighted nonlinear and transport terms ≤C √U K_n^-1/2 E_n/E_n^*; viscosity/paired diffusion ≤Cν K_n^-1 E_n/E_n^*; DA[q] ≤C√Z K_n^-3/2 E_n/E_n^*. Geometric K sums finite, no K≤CM restriction required. High derivatives of full A handled separately.

Entropy coefficient uses true dyadic Bernstein expansion and discrete convolution:
`K_n^-(j+3/2)||T_{≤n}||∞≤C Σ_{l≤n}2^{-(j+3/2)(n−l)}√Z_l`,
`K_n^-(j+5/2)||T_{≤n}||∞≤C Σ_{l≤n}2^{-(j+5/2)(n−l)}√U_l`.
Their ℓ² norms bounded by geometric-kernel ℓ¹ times √Z,√U. Sum w_n||T_{≤n}||∞² on branch M uses first divided M, branch U0K_n² second divided U0, giving C(Z/M+U/U0)≤2C. Consequently one aggregate coefficient times convex entropy = one actual budget; no duplicated square across lowpass layers.

For weight derivative, M AC nondecreasing, E_n^*=min(M,U0K_n²) AC nondecreasing with no jump and w_n′≤0, nonzero only M branch. Using B_n≤K_n^(2j) E_n:
`Σ |w_n′|B_n≤C(M′/M)Σ_{K_n≥√(M/U0)}K_n^-3≤C U0^1.5 M′/M^2.5.`
When threshold below K0, the bound still valid because (U0/M)^1.5≥K0^-3. Integral finite from positive M0. For Δw_n B_n use |Δw′|≤|w_n′|+|w_n+1′| and monotone upper envelope K_n^(2j)E_n≤K_n+1^(2j)E_n+1, NOT monotonicity of actual B_n. Thus Σ∫|d(Δw_n B_n)/dt| finite; valid actual weighted total TV. No assumed physical spectrum regularity beyond smooth prefix.

## 3. Stronger actual pairwise TV at min kernel (additional exact compatible result)

GENESIS aggregate proof controls TV of weighted full kernel, but CORE pairwise derivative bound extends to same min-weight, thereby controlling weighted variation of each actual signed mixed pairing and their sum. For n≤m, choose D_m=min(M,U0K_m²), w_nm=1/[D_m K_m^(2j+3)]. Exact mixed derivative from CORE with both T_t, transport, DA[q], Δ paired matrix, D²A; use branch estimates:

- **M branch:** verbatim CORE Schur with √Z_n norms, entropy kernel r^(j+3/2)√Z_nZ_m/M, nonlinear m receiver r^j K_m^-2√Z_n||P_m N||/M, n receiver r^(j+3) K_n^-2√Z_m||P_nN||/M. Contributions summed ≤C U^.25 Z^.25, etc. 
- **U0K_m² branch:** use ||T_n||₂≤C K_n^(j+1)√U_n, ||T_n||∞≤C K_n^(j+5/2)√U_n. Entropy coefficient is r^(j+5/2)√U_nU_m/U0. Nonlinear m receiver r^(j+1)K_m^-3√U_n||P_mN||/U0; n receiver r^(j+4)K_n^-3√U_m||P_nN||/U0. Schur and global NḢ^-1 bound give sum ≤C/(U0 K0²)√U||N||Ḣ^-1≤C U0^-1/4 Z^3/4/K0², integrable. Transport with derivative m uses r^(j+1)K_m^-1/2 √U√U_nU_m/U0, derivative n r^(j+7/2); DA[q] r^(j+1)K_m^-3/2 √Z√U_nU_m/U0; viscosity and paired transfer r^(j+1)νK_m^-1√U_nU_m/U0. All Schur finite, time integrable.
- **Entropy once:** adding branch sums (not full independent budgets) gives coefficient ≤(8/√a)[(C_j^B)² S_(j+3/2) (Σ Z_n/M)+(C_(j+1)^B)² S_(j+5/2)(Σ U_n/U0)] times entropy density, bounded by ONE constant times B_a. Offdiagonal exact factor2 via ordered sums. 
- **Weight switch:** only M branch w′ present; continuous AC min no jump. Pair estimate |dot w_nm C_nm|≤C M′/M² · r^(j+1) K_m^-1√U_nU_m, summable ≤C U0 M′/(M²K0), integrable. Low branch derivative zero. No missing switch term at equality (chain rule a.e., on equality plateaus M′=0 a.e. if fixed threshold).

Thus
`Σ_{n,m}∫ w_nm |C_nm′|<∞,quad Σ_{n,m}TV(w_nm C_nm)<∞`
uniform one-history finite T, with stronger min weight. This is compatible with GENESIS aggregate representation and can imply its TV directly via absolute sum; it is not an additional energy reserve. No duplicate spend of entropy: use either aggregate or pairwise bound as needed on same underlying contraction, not add them as independent coercive feedback.

## 4. Heat overlap and scope

GENESIS high projected heat Sylvester identity LK_W+K_WL=P_* W P_* is valid for self-adjoint W bounded on smooth prefix, fixed P_* commuting with L. The centered source formula retains W_t as required; [u·∇,L]=2div(S∇) sign verified with L=−Δ and divu=0. Splitting full advection into material W and semigroup/side projector commutators is legitimate on smooth prefix with high factors for convergence. Time-overlap denominator k²+l² differs from instantaneous curvature coefficient |k|⁶; constant W heat resolvent forcing is weighted |k|⁴, integrates curvature term exactly, not same instantaneous observable. No future bound on its signed forcing or endpoint upper follows from weighted time-L1. These identities are complementary to CORE weighted A-kernel, not additive reserve. P4 exact spectral sign acceptance as in 1f0a688: low receives 100/100, mediated high spectral curvature positive 99/100, first slab undecided (not negative), true orientation projection and centered W distinct.

The four-point migration/birth/lifetime audit in 508f348 explicitly keeps physical Q vs cutoff relabeling, old/new heat cross terms, and failure to remove high scale weights. The GENESIS stronger kernel does not repair that failure: both branch denominators still grow with receiver frequency (and possibly record), entropy coefficient finite only under these normalizations; signed orientation projection cross terms cannot be unweighted from bounded positive weighted mixture. No new J_E/A, ¾D3, higher future norm assumption, global result or infinite fixed-datum counterexample.
