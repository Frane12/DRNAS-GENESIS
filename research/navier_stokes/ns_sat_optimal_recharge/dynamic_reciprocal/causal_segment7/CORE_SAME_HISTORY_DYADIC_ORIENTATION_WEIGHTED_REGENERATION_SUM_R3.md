# CORE: all receiving bands, one actual fluid, weighted absolute regeneration and forcing

**DOKAZANO, same fixed NS history.** The full-orientation fixed receiver TV theorem extends to a summable family of all fixed dyadic receiving bands, with explicit critical amplitude/scale weights. It bounds actual raw positive variation and the actual nonlinear refeeding term, jointly over all bands, arbitrary time overlap and arbitrary record number, uniformly to a finite hypothetical singular endpoint. No different initial fields are combined; no scale reset, assumed donor monotonicity, assumed finite number of bands, or borrowed dissipation. The explicit weights and separate mixed-band terms remain; this is not unweighted F_1/F_2 closure.

## 1. One history, fixed spectral family, full orientation coefficient

Use the exact entropy and matrix law of CORE_FULL_ORIENTATION_FIXED_RECEIVER_TOTAL_VARIATION_ENTROPY_R3.md (c5d355ffa134b147bc3943dfada997277052d456) and independent audit. For fixed a>0, `A_a=I−ω⊗ω/(R+a)`, `Φ_a=√(R+a)−√a`,
`ν∫_0^t ∫D²Φ_a(ω)[∇ω,∇ω] ≤ B_a=Z0/(2√a)+U0/(2ν)`
along the one original smooth NS prefix, uniform t<T*. Matrix material derivative with actual q=Sω:
`(D_t−νΔ)A_a=DA_a[q]−νΣD²A_a[∂iω,∂iω],`
`||DA_a[q]||_F≤4|S|,quad ||D²A_a[v,v]||_F≤(8/√a)D²Φ_a[v,v].`
(The refined constant from independent audit may replace 8; we retain this valid explicit coefficient.)

Choose a **fixed** dyadic family P_n, n=0,1,..., receiving center scales K_n=2^n K0>0, bounded multipliers |φ_n|≤1 supported in |k|≤2K_n and for n≥1 also |k|≥K_n/2, with bounded finite overlap C_ov; n=0 may be a low ball. No cutoff moves with time. Define U_n=||P_n u||², Z_n=||P_nω||². By Plancherel,
`Σ U_n≤C_ov U,quad Σ Z_n≤C_ov Z,quad Z_n≤4K_n² U_n.`
The family need not be orthogonal pointwise, but finite spectral overlap controls these sums; one does not count the same entropy N times.

For j=1,2 define T_{j,n}=∇^j P_nω (tuple of ordered derivatives),
`B_{j,n}=∫ T_{j,n}·A_a(full ω) T_{j,n}.`
This is the actual nonnegative band-diagonal piece with complete full-field amplitude/orientation modulation. Pressure and all high interactions enter the true evolution of T_{j,n}. Cross terms T_n·A_a T_m for n≠m still signed and separate; not claimed controlled by diagonal sum.

Let M(t)=max_{τ≤t} Z(τ)>0, locally AC and nondecreasing. Define weights
`w_n(t)=1/[M(t) K_n^(2j+3)],quad s_{j,n}=w_n B_{j,n}.`
All estimates concern **one fixed** u0,ν,T, not a family of changing energy or higher data.

## 2. Exact nonlinear forcing and matrix modulation: sums before estimates of time

For each fixed n, exact differentiation gives (suppress indices)
`B′=2∫AT:T_t +2∫AT:(u·∇T)+∫T·DA[q]T +ν∫A:Δ(ΣT⊗T)−ν∫Σ T·D²A[∂iω,∂iω] T.`
No moving cutoff contribution here because P_n fixed. Actual receiving derivative is
`T_t=∇^j P_n curl N +νΔT,quad N=−P_Leray div(u⊗u).`
In particular the first nonlinear term
`G_{j,n}=2∫(A_a T_{j,n}):(∇^j P_n curl N)`
is the true signed geometric feeding from all modal interactions, not an imposed packet rate. The diffusion in T_t and coefficient diffusion transfer are retained separately with their true signs in the identity; for total variation only we bound absolute magnitudes.

Use Bernstein bounds from unitary Fourier Cauchy with support ≤2K:
`||T||₂≤(2K)^j√Z_n,quad ||∇T||∞≤C_{j+1}K^(j+5/2)√Z_n,quad ||T||∞≤C_j K^(j+3/2)√Z_n`
where C_m=(2π)^−3/2√[4π 2^(2m+3)/(2m+3)], and ||∇T||₂≤2K||T||₂, ||ΔT||₂≤4K²||T||₂. The analogous √U_n versions add one K derivative. The nonlinear receiving derivative satisfies ||∇^j P_n curl N||₂≤(2K)^(j+1)||P_n N||₂.

Full NS nonlinearity has **global** negative Sobolev estimate without pressure regularity:
`||N||_{Ḣ^-1} ≤ ||u⊗u||₂=||u||₄² ≤ C_GN U^(1/4) Z^(3/4).`
First inequality follows in Fourier from Leray contraction and divergence symbol divided by |k| (no minimal frequency); last is ordinary interpolation L²–L⁶ with ∇u L². Finite overlap gives Σ K_n^-2 ||P_n N||₂²≤C ||N||_{Ḣ^-1}², also for the low ball since 1/K0²≤4/|k|² on its support.

Therefore sum of absolute weighted **true nonlinear refeeding terms** is bounded pointwise on the same fluid by
`Σ_n w_n |G_{j,n}| ≤ C/M Σ K_n^-2 √Z_n ||P_n N||₂
≤ C/(M K0) √Z ||N||_{Ḣ^-1}
≤ C/K0 U^(1/4) Z^(5/4)/M
≤ C/K0 U0^(1/4) Z^(1/4).`
Its time integral finite on finite T* by ∫Z≤U0/(2ν) and Hölder. No splitting into independent phase episodes; every overlapping feeding interaction appears in the actual N_n and is bounded once in the dyadic sum. This is a genuinely summable high-receiver weighted Duhamel forcing bound, not only a fixed low receiver projection.

Other derivative terms, weighted and summed before time integration:
- Receiver diffusion and matrix Δ paired transfer: ≤Cν Σ K_n^-1 Z_n/M≤Cν/K0.
- Transport: ≤C√U Σ K_n^-1/2 Z_n/M≤C√U0/K0^.5.
- DA[q] source: ≤C√Z Σ K_n^-3/2 Z_n/M≤C√Z/K0^1.5.
- Full orientation Hessian diffusion: ≤(8/√a) C_j² [Σ Z_n/M] ν∫D²Φ[∇ω,∇ω]≤constant times the **same single all-scale entropy density**, because Σ Z_n/M≤C_ov Z/M≤C_ov. Thus arbitrary number of receiver bands does not multiply the entropy budget.

All finite sums extend to countably many bands by nonnegative monotone convergence of the absolute bounds. Thus, for t<T* on the same prefix,
`Σ_n ∫_0^t w_n |B′_{j,n}| dτ ≤ C(U0,Z0,ν,a,K0,T*,j,C_ov).`
In particular positive nonlinear forcing and true positive raw band geometry variation have finite weighted total integral. This is stronger than only endpoint comparisons or variation of normalized stores. It covers actual nonlinear feeding after genuine decay because the integrand is the true whole-history positive variation, not imposed episode classification.

For s derivatives, `|w_n′|B_n≤ M′/(M² K_n^(2j+3)) ||T||₂² ≤ C M′/M² · U_n/K_n` using B≤K^{2j+2}U_n. Sum≤C U0 M′/(M² K0), integral≤C U0/(M0 K0) since M nondecreasing. Hence also
`Σ_n TV_[0,t] s_{j,n} ≤ C' quad	ext{uniformly } t<T*.`
No assumption of actual frequencies monotone, only the mathematical running record M.

## 3. Actual regeneration cost, overlaps and incomplete cycles

For a fixed receiver n, physical storage B_n can rise after decay arbitrarily many times, e.g. on any [l,r] with positive net increment. Since w_n(t) nonincreasing,
`w_n(r) [B_n(r)−B_n(l)]_+ ≤ ∫_[l,r] w_n (B_n′)_+ dt.`
Thus all temporally disjoint positive net-regrowth intervals of that band, including incomplete final ones, have summed weighted amplitude bounded by the above. Across different bands these intervals can overlap arbitrarily in time—summed weighted positive-variation measures are already finite. Within a band overlapping selected windows must use the measure of their union, or charge only genuinely new variation; counting one increment several times would be artificial double counting. No number-of-episodes or minimum duration assumption. Alternately the actual signed feeding term G has summable weighted positive part even when other physical terms delay net growth. This supplies a precise necessary obstruction to any hypothetical divergent fixed-fluid renewal at these weights.

If a moving diagnostic selects one or a finite overlapping set of dyadic receivers at each time, its true source/variation integrals are bounded by the all-band sums without requiring cutoff monotonicity. Migration of the storage itself between different projection definitions is distinct; this proof does not identify such switching jumps with real source. The chosen smooth monotone moving cutoff theorem in prior archive handles actual derivative of that separate selector with explicit cutoff-history terms.

## 4. Optional stronger low-side denominator

One can improve the M factor for receiving scales already small relative to full record by setting
`D_n(t)=min{M(t),U0 K_n²},quad widetilde w_n=1/[D_n K_n^(2j+3)].`
For nonzero U0 both positive, D_n locally AC and nondecreasing; switches at most once per band, continuous. On the high side D_n=M use previous sums. On low side D_n=U0 K_n² use √U_n versions of Bernstein:
- entropy coefficient Σ_low Z_n/(U0 K_n²)≤4Σ U_n/U0≤4 C_ov;
- weighted true nonlinear feeding ≤C/U0 Σ_low K_n^-3 √U_n ||P_n N||₂≤C/(U0 K0²) √U ||N||Ḣ^-1≤C U0^-1/4 Z^3/4/K0², integrable;
- transport ≤C√U0 Σ K_n^-1/2 U_n/U0, DA source ≤C√Z Σ K_n^-3/2 U_n/U0, diffusion ≤Cν Σ K_n^-1 U_n/U0; each sum bounded by finite overlap;
- normalization derivative only on high side where D_n=M, same integrable bound as above, no boundary Dirac term because min continuous AC.
Thus the same weighted absolute variation and feeding sums hold also with `D_n=min(M,U0 K_n²)`. This removes growth of the M factor from already low receivers, but retains substantial K weight. It is an optional defined normalization, not an assertion that any physical receiving scale becomes bounded.

## 5. Precisely what remains open

This exact summation is across **one** full fluid history and all fixed dyadic receivers. It narrows weighted temporal regeneration without using age of packets, imposed phase decay, or low/high pump monotonicity. It does NOT remove the scale/amplitude weights. The unweighted full F_j has signed mixed cross terms ∫T_n·A_a(full ω)T_l; A_a may itself have arbitrary Fourier support, so Plancherel orthogonality of T_n does not diagonalize that quadratic form. Those cross terms cannot be replaced by zero or charged to the diagonal result without proof. Nor does finite sum of weighted positive variation imply control of raw unweighted F_j or the full high-centered nonlinear HHHH renewal. These are precisely the remaining amplification/geometry and ownership problems.

Previous actual high-band perturbation families demonstrate why K dependence cannot be silently erased (they concern different data and large decay variation, not this fixed-datum proof). Present result is the actual nonlinear Duhamel same-history refeeding bound with honest weights and full orientation coefficient. No new reserve: entropy is one direct consequence of original energy ∫Z, its use here summed once with finite overlap; J_E/A and ¾D3 remain intact. Global cumulative closure and regularity remain OPEN.
