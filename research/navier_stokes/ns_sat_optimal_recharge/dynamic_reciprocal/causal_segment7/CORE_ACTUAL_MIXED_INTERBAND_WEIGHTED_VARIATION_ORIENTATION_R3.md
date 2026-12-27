# CORE: actual mixed interband orientation storage and weighted total variation in one full NS history

**DOKAZANO, one fixed history.** All genuine off-diagonal mixed pairings of dyadic derivative receivers with the full unfiltered orientation matrix have summable weighted absolute variation, including signed actual nonlinear feeding. This extends the prior diagonal all-dyadic result without discarding cross terms or assuming phase decorrelation. The weight is determined by the larger receiving scale of a pair. It is an exact weighted low-pass mixture identity, not an equality to unweighted F_1/F_2. Removal of weights and the full high-frequency projected remainder remain OPEN.

## 1. Exact full mixed decomposition and weighted identity

On any smooth finite prefix of one unforced R³ solution at fixed ν>0, fix a>0, A_a=I−ω⊗ω/(R+a), R=|ω|², M(t)=max_{τ≤t} Z(τ)>0. Use smooth dyadic P_n with K_n=2^n K0>0, n≥0, real bounded multipliers supported |k|≤2K_n, n≥1 also |k|≥K_n/2, finite overlap C_ov, and choose partition unity Σ P_n=I. Such a standard nonnegative partition can use differences of dilated nonincreasing smooth radial cutoff. No moving cutoff. Set T_n=∇^j P_n ω, j=1,2 with all ordered derivatives (mixed Hessian multiplicities kept), U_n=||P_nu||²,Z_n=||P_nω||². For each n,m define real mixed scalar
`C_nm=∫ T_n·A_a(full ω) T_m=C_mn.`
This is not a freely assigned phase term: actual full ω and all actual Fourier phases enter A and both receiver derivatives. In general C_nm has either sign.

On smooth prefixes, endpoint ∑||T_n||₂ is finite by any fixed extra Sobolev derivative of the actual smooth field at that endpoint and geometric Cauchy; no uniform bound of that high norm assumed near T*. Thus the unweighted full quadratic identity holds at each smooth endpoint and by partial sum convergence:
`F_j=Σ_n C_nn+2Σ_{n<m} C_nm.`
The factor 2 counts each unordered off-diagonal pair exactly in the actual expansion. Positivity of A does not set C_nm to zero.

Define α_n=K_n^(−(2j+3)), descending to zero, and actual pair weight w_nm=α_max(n,m)/M. Then **exact weighted** identity is
`W_j=Σ_{n,m} w_nm C_nm
=(1/M) Σ_{ℓ≥0}(α_ℓ−α_{ℓ+1}) ∫ [Σ_{n≤ℓ}T_n]·A_a(full ω)[Σ_{m≤ℓ}T_m] ≥0.`
Proof: α_max(n,m)=Σ_{ℓ≥max(n,m)}(α_ℓ−α_{ℓ+1}), expand each finite low-pass square, interchange absolutely summable weighted pair sums. For explicit endpoint convergence even without an extra high norm, |C_nm|≤||T_n||₂||T_m||₂, and for n≤m,
`w_nm|C_nm|≤C (K_n/K_m)^j K_m^-3 √Z_n Z_m/M.`
Geometric Schur summation and finite overlap give absolute sum≤C K0^-3 Z/M. Therefore weighted pair sum and mixture converge at every smooth endpoint, uniformly bounded by energy+record factors. The exact mixture includes all off-diagonal phases, no deletion or fictitious independence. It is a defined low-pass-weighted quantity, not F_j times one scalar. The subsequent pairwise TV bound is stronger than only variation of this signed mixture.

## 2. Full mixed derivative, no phase coefficient frozen

For n≤m, fixed P_n,P_m, write T=T_n,V=T_m, A=A_a(full ω). With q=Sω, exact matrix material law
`(D_t−νΔ)A=DA[q]−νΣ_i D²A[∂iω,∂iω]`
and actual ∂tT_n=∇^j P_n curl N+νΔT_n, N=−P_Leray div(u⊗u). Differentiating C_nm and integrating all material transport/diffusion product transfers (no cutoffs moving):
`C_nm′=∫ V·A T_t +∫ T·A V_t +∫ V·A(u·∇T)+∫ T·A(u·∇V)
+∫ T·DA[q]V +ν∫ A:Δ(Σ T_α⊗V_α)−ν∫Σ_{α,i}T_α·D²A[∂iω,∂iω]V_α.`
For off-diagonal contribution to full F_j derivative, multiply entire this expression by 2 (or sum all ordered n,m once). Exact mixed signed nonlinear term includes BOTH receiving derivatives
`G_nm=∫ V·A ∇^jP_n curl N +∫ T·A∇^jP_m curl N.`
It is not the scalar spectral curvature-energy exchange, and no sign is imposed.

Use Φ_a=√(R+a)−√a, direct full-energy consequence
`E_a=ν∫D²Φ_a(ω)[∇ω,∇ω],quad ∫_0^t E_a ≤ B_a=Z0/(2√a)+U0/(2ν).`
Also ||DA[q]||_F≤4|S|, ||D²A[v,v]||_F≤(8/√a)D²Φ[v,v] by fixed-receiver entropy proof. Thus absolute mixed Hessian-coefficient diffusion term ≤(8/√a)||T_n||∞||T_m||∞ E_a. All spatial integrations valid on each smooth prefix, T derivatives L², A bounded and ordinary cutoff limits, no additional high-norm bound postulated.

## 3. Comparable and widely separated receivers: Schur summation

Let r_nm=K_n/K_m=2^{n−m} for n≤m. Define S_γ=1+2/(2^γ−1), γ>0, the symmetric row sum of kernel 2^{-γ|n−m|}. For sequences a_n,b_m≥0, `Σ_{n,m}2^{-γ|n−m|}a_n b_m≤S_γ||a||ℓ²||b||ℓ²` by Schur/Cauchy; restriction to n≤m also valid. Comparable-band pairs (bounded |n−m|) have finite multiplicity; widely-separated pairs have these exact decaying scale factors. No estimate assumes spectral support disjoint in A, or that its phase correlations vanish. Define C_m^B=(2π)^−3/2√[4π 2^(2m+3)/(2m+3)] (Bernstein constants as prior). Then ||T_n||₂≤(2K_n)^j√Z_n, ||T_n||∞≤C_j^B K_n^(j+3/2)√Z_n, gradient/Laplacian similarly.

**Single entropy coefficient.** Weighted mixed entropy multiplier for ordered pair ≤(8/√a)(C_j^B)² r_nm^(j+3/2)√Z_nZ_m/M. Sum over all ordered pairs (thus exact factor2 off-diagonal) gives
`(8/√a)(C_j^B)² S_{j+3/2} (Σ Z_n/M) E_a ≤(8/√a)(C_j^B)² S_{j+3/2} C_ov E_a.`
Integrated ≤that constant times the one physical B_a. There is no separate entropy debit per pair, even for infinitely many comparable and widely separated bands.

**Actual nonlinear mixed feeding.** Since ||∇^jP_m curl N||₂≤(2K_m)^(j+1)||P_m N||₂, derivative in m gives weighted ≤C/M, r_nm^j K_m^-2√Z_n ||P_mN||₂. Derivative in n gives ≤C/M, r_nm^(j+3) K_n^-2√Z_m ||P_nN||₂. Schur and Cauchy over actual bands yield
`Σ_{n,m} w_nm |G_nm| ≤ C/(M K0) √Z ||N||_{Ḣ^-1} ≤ C/K0 U0^(1/4) Z^(1/4).`
Here Σ K_n^-2||P_nN||₂²≤C||N||Ḣ^-1², and actual (||N||Ḣ^-1≤||u⊗u||₂≤C U^{1/4}Z^{3/4}). All modal pressure projections included in N; no external source or isolated Fourier jet. Time integral finite on finite T by ∫Z≤U0/(2ν).

**Other full mixed terms.** Weighted absolute terms for n≤m bounded by same geometric products:
- transport with derivative on m: (C r^j K_m^-1/2 √U √Z_nZ_m/M); derivative on n: (C r^{j+5/2}K_m^-1/2 √U √Z_nZ_m/M);
- DA[q] source: (C r^j K_m^-3/2 √Z√Z_nZ_m/M);
- actual receiver viscosity on m and n, plus matrix Δ transfer from Δ(T⊗V): (Cν r^j K_m^-1 √Z_nZ_m/M) (use K_n≤K_m).
Schur yields respective total bounds (C√U0/K0^{1/2}), (C√Z/K0^{3/2}), (Cν/K0), since ΣZ_n/M≤C_ov. Finite time integrals. These are absolute bounds for the exact signed terms, not assertions about their physical signs.

All constants are combinations of finite fixed j,ν,a,K0, Fourier constants, overlap and S_γ, independent number of receiver pairs, record episodes, time ordering, actual phase reactivations and endpoint t<T*. Nonnegative finite partial sums of these absolute estimates extend to countably many pairs via Tonelli/monotone convergence in space-time; no exchange of conditional series assumed. Consequently
`Σ_{n,m} ∫_0^t w_nm |C_nm′| dτ ≤C(U0,Z0,ν,T,a,K0,j,C_ov)`
uniformly t<T*. This controls actual signed mixed refeeding in magnitude after genuine decline; phase cancellations can only reduce the signed accumulated contribution. For any raw positive increment in C_nm on interval [l,r], its weighted cost ≥w_nm(r)[C_nm(r)−C_nm(l)]_+. The analogous negative-variation estimate holds. Across different pairs selected windows may overlap freely; within a pair count its actual derivative measure once, not repeated bookkeeping.

Weight derivative retained: using ||T_n||₂≤(2K_n)^(j+1)√U_n,
`|w_nm′ C_nm|≤C M′/M² · r_nm^(j+1) K_m^-1 √U_n U_m.`
Schur sum ≤C U0 M′/(M²K0), time integrable by M nondecreasing M0>0. Hence also
`Σ_{n,m} TV_[0,t](w_nm C_nm)≤C',quad TV(W_j)≤C'.`
Absolute endpoint summability above and absolute derivative-time summability justify the weighted identity in §1 along whole smooth prefix, and integrating its signed series. For nondecreasing M this is a property of the defined running maximum, not a monotone-fluid assumption.

## 4. What this does and does not establish

This is actual mixed interband signed geometry, including all phase couplings through A and actual N. Earlier diagonal-only concern is resolved **at this max-scale weight**. We do not set a spectral cross term to zero except when orthogonality truly holds for scalar A=I and disjoint sharp receivers, and do not infer projected F2 sign from ordinary spectral curvature.

The unweighted identity F_j=Σ C_nn+2Σ C_nm is exact at smooth endpoints, but nothing in the weighted variation theorem bounds `Σ |C_nm′|` or `Σ C_nm` uniformly as M,K grow: inverse weights (M K_{max}^{2j+3}) may be arbitrarily large, so summability with positive decreasing weights does not imply unweighted summability. The exact weighted low-pass mixture is not one scalar multiplier of the full store. Actual scalar curvature vs orientation-projected terms and unweighting on critical high receivers remain open. No new J_E/A or ¾D3: entropy derived once from ∫Z and used with summed coefficient above. No fixed infinite singular counterexample and no global regularity claim.
