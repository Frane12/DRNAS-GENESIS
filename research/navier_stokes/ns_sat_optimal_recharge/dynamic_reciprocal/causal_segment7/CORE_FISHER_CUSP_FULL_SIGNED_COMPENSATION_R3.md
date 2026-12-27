# CORE: actual Fisher cusp ratio violation and compensating centered viscous T on growing full R³ NS

**DOKAZANO, local:** for each prescribed ν>0 there exist smooth compact solenoidal R³ data with strict χ>1, Z′>0, Fisher quartic/Hessian ratio >8, and strictly NEGATIVE full signed J′ in the Fisher covariance identity. This is a genuine compensating pressure/deformation/diffusion balance on the actual full NS initial derivative, not an assumed universal sign, not an improved inequality constant, and not a cumulative closure. We identify the physical mechanism and separately provide a reproducible periodic heat diagnostic of relative regeneration.

## 1. Full identity, normalization, and cusp evolution

Let R=|ω|², U=||u||²,Z=||ω||²,A=||∇ω||²,P=<ω,q>, q=Sω, Y=P−νA=Z′/2, χ=UY/(ν Z²). Put ρ=R/Z, f=(ω·q−ν|∇ω|²)/Z, k̄=∫f, g=f−k̄ρ. For positive fixed normalized regularizer ε, write v=log(ρ+ε), h′=v+1, B_h=∫ρ h′, C=∫h′g, I=∫(ρ+ε)|∇v|², J=C+ν I/2. With F_ij=∂i p ω_j+2νΣℓ ∂ℓu_i∂ℓω_j and A_mat=∇u, the exact signed identity is
`J′=∫(h′−B_h)T−4k̄C+2∫g²/(ρ+ε)−ν∫(ρ+ε)∇v·S∇v−ν²∫(ρ+ε)|∇²v|²,`
`T=(|q|²−4ν∇ω:∇q+2ν∇ω:(∇ω A_mat)+2ν²|∇²ω|²−ω·div F)/Z.`
See earlier CORE_NORMALIZED_ENSTROPHY_COVARIANCE_BOTH_CROSSINGS_R3.md for independent full differentiated q and covariance identities. One physical addition: for initial unnormalized regularizer η=εZ, the exact pressure-weighting cancellation is
`h′−B_h=log(R+η)−μ,quad μ=Z^-1∫R log(R+η);`
and since ∫g=0, C=∫(log(R+η)−μ)g. The large common −logZ cancels exactly, including when Z is enlarged by a remote packet. The regularizer ε is chosen for each datum and then held fixed in the time derivative.

For a genuine planar heat shear u=(0,U_s(x,t),0), w=∂xU_s, w_t=νw_xx, pressure spatially constant and q=0. The vorticity is perpendicular to the velocity gradient and no vortex stretching is present. In an interior initial cusp w=x^{3/2}, let r=w², `n=(r+η)v_x⁴,d=(r+η)v_xx²` with v=log(r+η) modulo spatially constant normalization. At η=0 (local positive x only), exact initial expressions are
`r=x³,r_t=(3/2)νx,v_t=(3/2)ν/x²`,
`n=81/x,d=9/x,n_t=−405ν/(2x³),d_t=−81ν/(2x³)`.
Consequently the pointwise density ratio is 9 and its initial derivative is +18ν/x². Both densities actually decrease, but the Hessian density loses relative strength faster. This is one mechanism producing an apparent regeneration of relative Fisher amplification while physical diffusion removes both contributions.

At finite η(t)=εZ(t), with r_t=2νw w_xx and η′=εZ′, set V_t=(r_t+η′)/(r+η). Exact formulas:
`n_t=(r_t+η′)v_x⁴+4(r+η)v_x³ ∂x V_t,`
`d_t=(r_t+η′)v_xx²+2(r+η)v_xx ∂xx V_t.`
Both normalized integrals carry the same 1/Z factor, so its derivative cancels from their ratio. Their integrated ratio derivative is (N′D−ND′)/D². The pointwise cusp derivative does NOT imply an integrated sign: lower cutoff/rounding terms in these derivatives are O(δ^-2), may dominate, and pressure/geometry can change the story in a general flow.

In the signed J′ formula, the pure shear T=2ν²w_xx²/Z and ∇v·S∇v=0. In the cusp, 2g²/(ρ+ε)−ν²(ρ+ε)|∇²v|² has positive leading 9ν²/(8 Z x) at η=0, but its centered T carries 3log x times that same coefficient, giving a negative log-squared integrated contribution. The following construction proves that this compensation remains real in full R³ NS with positive stretching, not just in exact planar heat shear.

## 2. Compact cusp and growing remote packet, ordered limits

Use wδ and fδ exactly as in CORE_FISHER_HESSIAN_SHARP_RATIO_ACTUAL_VORTICITY_R3.md: wδ=x^{3/2} on [2δ,1], smooth δ-scale flat onset and flat end; two disjoint signed correction bumps with flat zeros ensure ∫wδ=∫xwδ=0 and fδ''=wδ gives compact fδ. There are no simple zeros of wδ in the scalar limiting profile. Fix compact smooth nonzero nonnegative φ(y,z). Define u_L=(ψ_y,−ψ_x,0), ψ=fδ(x)φ(y/L,z/L), exact compact solenoidal velocity. Initial η=δ³>0.

For fixed δ let L→∞. In transverse scaled coordinates y/L,z/L, the leading shear velocity is (0,−fδ′φ,0), R_s=wδ²φ², and all physical derivatives in y,z carry factors L^-1. Denote leading Z_s=∫R_s, A_s=∫wδ′²φ²; both have finite uniform upper bounds as δ↓0, and Z_s has strictly positive lower bound. Let v_0 be a fixed smooth compact solenoidal packet with P_v>0 (constructed from reversed Gaussian streamfunction in CORE_CHEAP_METRIC_FINITE_DISJOINT_REGENERATION_R3.md by compact cutoff). Denote its U_v,Z_v,A_v and P_v. Add distant v_B(x)=B v_0((x−x_B)/B), choosing B³=K L² for fixed K>0 so large that K P_v exceeds ν supδ A_s by a strict positive margin.

The supports are disjoint at the initial time. Physical norms and P add exactly. For fixed δ, as L→∞:
`Z/L²→Z_* = Z_s+K Z_v>0,quad Y/L²→Y_*=K P_v−ν A_s>0,quad k̄→k_*=Y_*/Z_*.`
Here shear P/L²→0 because leading q=0; remote A_B=B A_v is lower order; total U/L² diverges since remote U_B=B^5 U_v. Therefore χ=UY/(ν Z²)→∞, and actual Z′>0. All Z_*, k_* are uniformly bounded as δ→0, with positive lower margins. At each finite datum choose ε=η/Z(0)>0, fixed in time.

For unnormalized Fisher Nη=∫(R+η)|∇log(R+η)|⁴ and Dη similarly with Hessian squared, the remote contributions are exactly B^-1 times those of fixed v_0 at the same η. They disappear compared with L² for fixed δ,η as L→∞. After dividing by L² the shear contribution converges to the x-only functionals of R_s=wδ²φ² at regularizer η. This is ordinary dominated convergence for finite δ,η; no assumption about transverse nodal sets when η→0. **The order is important:** δ fixed, η=δ³, L and separation large after δ. We do not interchange limiting operations or assert estimates uniform at fixed L as η goes to zero.

On cusp [2δ,1] define t=R_s/(R_s+η)∈[0,1]. Then
`n_s=81φ² t³/x,quad d_s=φ²(36t−108t²+81t³)/x.`
As δ→0, both integral log coefficients are 81∫φ² and 9∫φ²: for each φ>0 the correction from setting t=1 is O(1+|logφ|) times φ², and φ²|logφ| integrable. Lower rounded transition contributes O(1) from wδ derivatives and η=δ³; fixed correction bumps/end contribute O(1) by flat-zero estimates. Thus
`lim_{δ↓0}lim_{L→∞} Nη/Dη=9.`
For sufficiently small finite δ and large finite L there is strict ratio>8. Unlike a constant adjustment, this tracks actual cusp shape and rounded interface.

## 3. Exact full pressure, mixed derivative, and strain terms in this limit

All estimates here first fix δ,η. On the shear, only leading A_mat component A_21=−wδφ can be nonzero. Its leading trace A_mat² is zero; actual trace is O(L^-2) pointwise in transverse scaled coordinates, with support measure O(L²) and bounded finite fixed-δ profile derivatives. Hence ||tr A_mat²||₂=O(L^-1). The actual self pressure Hessian ||H_p||₂≤C||tr A_mat²||₂ by bounded Fourier Riesz products (not L∞ Leray). Weighted pairing with ω_iω_j and h′−B_h is o(L²), using bounded weight at fixed η after cancellation of common −logZ and ||ω²||₂=O(L). No claim of pressure-free compact 3D flow. The mixed F term has leading only i=y,j=z (the x-derivative of u_y multiplied by x-derivative of ω_z), so its divergence is transverse and subleading. The actual ∇ω A_mat leading contraction vanishes (∇ω has only row z,column x, A has only row y,column x), q and ∇q have zero leading parts. Thus the shear leading T is exactly 2ν² wδ″²φ²/Z, and the Fisher strain contraction has zero leading part since ∇v is x-only and S_xx=0.

For the remote packet p_B=B² p_v((x−x_B)/B), H_p scales with factor 1, all velocity/ω/q amplitudes bounded independently B, ν-gradient corrections in T vanish after normalization as B→∞ for fixed η, and remote T leading is |q_v|²−ω_v·H_pv ω_v, divided by Z. Indeed pressure divergence in F = H_pω by divω=0; compact v_0 is smooth, H_pv bounded, and that leading numerator is O(R_v) where R_v=|ω_v|². Remote g raw is also O(R_v) after the viscous part disappears. The Fisher strain and Hessian terms on remote carry factors B^-2 and B^-4 and vanish in this ordered limit at fixed η.

At finite δ,L,B the actual total pressure is the sum of the two self pressures, exactly, since velocity gradients have disjoint support and tr(A_total²)=tr(A_s²)+tr(A_v²). Cross Hessian effects in T on either support tend uniformly to zero as separation grows, by Poisson kernel decay away compact source. Choose separation after each finite parameter choice, preserving all desired strict margins in J′. The remaining fields and spatial derivatives in the initial derivative are exactly additive on disjoint supports. This fully includes the actual pressure (not a surrogate) and all spatial dimensions. No infinite separation is required.

## 4. Leading full signed compensation

After taking large-L and separation limits for fixed δ,η, the centered logarithmic mean becomes
`μ_* = (∫R_s log(R_s+η)+K∫R_v log(R_v+η))/Z_*.`
It is bounded uniformly as δ→0,η=δ³. Both R_s log and R_v log are integrable bounded uniformly; flat zeros harmless. The limiting C is the sum of shear and remote centered contributions. Its raw shear g numerator is −ν wδ′²φ²−k_*R_s, and remote is ω_v·q_v−k_*R_v. C=O(1) uniformly δ because wδ′² log(wδ²φ²+η) is uniformly integrable: x log x on core, O(δ²|logδ|) in transition, fixed flat bumps/cutoffs outside. Consequently −4k_*C=O(1).

The remote inviscid T and g numerators are O(R_v), so their weighted T and g²/(ρ+ε) contributions are O(1) uniformly η; even simple remote vorticity zeros cause no defect because the ν-gradient term was removed in the fixed-η large-B limit. This step does NOT assume `|∇ω_v|^4/R_v` integrability. Such a bound would generally be false at simple zeros.

For shear weighted T on cusp, wδ″=(3/4)x^-1/2, so the exact leading integral is
`(9ν²/(8Z_*)) ∫φ²∫_{2δ}^1 [3log x+log(φ²+η/x³)−μ_*] dx/x.`
The second logarithm is bounded in absolute by C+|logφ²| when φ>0, so its integrated contribution is O(log(1/δ)); same for μ_*. The leading part is therefore
`−(27ν²/(16 Z_*))(∫φ²) log²(1/δ)+O(log(1/δ)).`
Lower onset transition has ∫wδ″²=O(1) and |log(R_s+η)|=O(|logδ|) plus bounded upper envelope; correction bumps and upper cutoff have uniformly finite weighted derivative integrals (flat endpoints, or simply the η-bound O(|logδ|) times bounded w″²). Thus the above leading negative log-squared term is genuine and cannot be offset by other weighted T parts.

The shear positive g² term is O(log(1/δ)) since `wδ′⁴ φ⁴/(wδ²φ²+η)≤φ² wδ′⁴/wδ²` and the latter has O(log) integral as proved previously. The same scalar flat-zero estimate gives Dη/L²=O(log) from derivative bounds; the signed Hessian reaction itself is retained as nonpositive and indeed has magnitude O(log). No reliance on estimating positive g² separately on arbitrary simple nodal zeros in R³: in the shear limit only the scalar flat zero profile enters; all finite-L errors were taken small first at fixed η. The shear strain term vanishes in the limit. Consequently the **full signed** J′ tends to
`−(27ν²/(16 Z_*))(∫φ²) log²(1/δ)+O(log(1/δ)) <0`
for sufficiently small δ. The coefficient is bounded away from zero since Z_* upper bounded and φ fixed nonzero. Choose such a finite δ, then sufficiently large finite L and sufficiently distant packet to preserve strict J′<0, ratio>8, χ>1, Z′>0. This is a true physical compensating viscous T feedback at high excess with actual remote stretching and pressure.

Smooth compact initial data yield a local smooth unforced NS solution; regularized observables and derivatives are continuous in sufficiently high Sobolev norms for each finite choice and fixed ε, so these strict signs persist for some data-dependent short interval. No uniform lifetime asserted, no requirement that ratio later crosses 8, no general J monotonicity.

## 5. Reproducible planar heat diagnostic (NUMERIČKI, separate from proof)

Companion script core_periodic_heat_shear_fisher_diagnostics.js uses periodic x length 8, ν=1, δ=.005, η(0)=1e-8, f unimportant for the periodic case since w has zero mean via one compensating smooth bump. It applies the exact heat multiplier exp(−νk²t) to Fourier coefficients at each requested time; derivatives through order four and all finite-ε signed terms are evaluated by quadrature (floating point, no interval certificate). ε=η(0)/Z(0) fixed; η′=εZ′ included for ratio derivative. At N=65536:
| t | N/D | (N/D)′ | J′ |
|---:|---:|---:|---:|
| .000001 | 5.603259318 | +69127.5257 | −1974.96056 |
| .00001 | 5.641145151 | −1427.04810 | −1684.02714 |
| .0001 | 5.538721091 | −931.360622 | −1552.13955 |

N=32768 independently gives ratios 5.603259323, 5.641145151, 5.538721091 and same signs with closely matching derivatives. Centered finite difference of J at t=.00001, h=1e-7 gives −1684.02803 versus explicit −1684.02714; ratio derivative −1427.01357 versus −1427.04810. These are resolved numerical diagnostics of relative ratio rise/fall during actual heat diffusion and persistently negative J′ in that window. Their ratio is *not* >8 in this moderate rounded/cutoff choice; the actual >8 result is the separate exact ordered construction, not a numerically inferred claim. Exact planar heat is periodic not finite-energy R³; pressure zero there only, in contrast to the full proof above.

## Verdict

The ratio violation is caused by a rounded amplitude interface where the quartic and Hessian densities have different relative decay rates; the full signed balance contains a larger centered viscous source of negative logarithmic order squared in a genuine active class. This is an example of physical compensation **without requiring the invalid coefficient 8**. We have not proved this compensation universal, a later ratio reversal mandatory, or any finite total cumulative bound across infinitely many recurrences of one fixed NS path. No new discipline is spent: J_E/A and ¾D3 remain untouched.
