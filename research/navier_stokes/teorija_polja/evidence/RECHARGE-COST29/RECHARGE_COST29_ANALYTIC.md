# RECHARGE-COST29: moving high-alignment stock and a bounded far source

For smooth unforced NS on R³, use E=||u||²/2, Z=||ω||²/2, M(t)=max_{s≤t}Z(s), P=∫ω·Sω, D=||∇ω||², F=(P−νD)/Z², dτ=Zdt, r=|ω|, ξ=ω/r and α=ξ·Sξ where r>0. E'=-2νZ and Z'=P−νD. Treat the zero flow separately. These are exact identities on smooth intervals, with sufficient Sobolev decay for spatial integrations. The remaining near nonlinear term is **not** shown to be paid by the full dynamics.

## 1. Exact threshold budget and gap cost

Choose β>0 from any fixed initial-data scale; no fitting or inequality concerning β is needed. Let θ(t)=βM(t), b=(α−θ)_+, W_j=∫r²b^j, g=r b^(3/2), K=(W₃/2)^(1/3)/M^(4/3). The material strain, vorticity and pressure equations give D_tα=−α²+|(I−ξξᵀ)Sξ|²−ξ·H_pξ plus viscosity and D_t r²=2αr²+viscosity. The exact material production of r²b³ therefore includes

    2αr²b³−3α²r²b²−3θ′r²b²
      = −r²b⁴−4θr²b³−3(θ²+θ′)r²b².

Let Bθ denote the rest of the physical source:
    
    Bθ = 3∫r²b²( |(I−ξξᵀ)Sξ|² − ξ·H_pξ) − ν∫ Dθ,
    Dθ = 6r²b |∇b|²
          + 6b² Σ_j (∂jω)·[S−(θ+2b/3)I](∂jω)
          +12b² Σ_j (∂jω)·(∂jS)ω.

For the joint Hessian Dθ, differentiate fθ=r²[(ω·Sω)/r²−θ]_+³ as in the untruncated UNIFIED26 calculation, treating θ as spatially constant. Its spatial extension at r=0 is locally C^{1,1} as a function of (ω,S), with spatial derivative zero a.e. on r=0. Thus the cubic positive part requires no extra singular threshold term. On a regular moving boundary α=θ, both fθ and ∂_n fθ vanish (even if threshold is moving). This removes both explicit Reynolds moving-boundary and diffusion interface terms for this density, unlike a hard-masked enstrophy budget. The whole-space argument avoids any regular-boundary assumption; cutoffs can justify integrating spatial transport and diffusion.

Consequently, a.e. where W₃>0,

    K' = K/(3W₃) [Bθ−W₄−4θW₃−3(θ²+θ′)W₂] − (4/3)(M'/M)K.

On a completed gap below the running record, M and θ are constant. If K rises between endpoints, the signed physical source integral ∫K Bθ/(3W₃) dt is at least ΔK +(4θ/3)∫Kdt, plus both strictly nonnegative contributions of W₄ and 3θ²W₂. Interpret near K=0 using (K−δ)_+ and the indicator K>δ. This is a true lower cost in the alignment-source budget, not yet in units of kinetic-energy loss. The actual extra decay factor in the joint differential relation is exp[−(4/3)∫θ dt], with no reset or fit; treating it as a guaranteed decay without retaining Bθ would be invalid.

By Hölder, F≤2θ/Z+2K(M/Z)^(4/3), and quartic loss yields in energy clock

    K_τ+(F−2θ/Z)_+² (Z/M)^(4/3)/12 + (4θ/(3Z))K ≤ K Bθ/(3ZW₃).

On records θ/Z=β, so low alignment spends at most 2βτ in log-record growth. By Cauchy, uniform bounded high-alignment record cost suffices. For example, the signed physical-source prefixes uniformly upper bounded after clipping at K=δ would give this by integration and monotone convergence. This specifies the unresolved part; it is not substituted for proof.

## 2. Unconditional removal of far pressure and turning

Let H_p=∇²p, −Δp=tr((∇u)²). Split the distributional Hessian Newton kernel itself into its smooth tail outside a fixed positive physical radius R and its remaining local distribution. The tail has pointwise bound C/R³, and ||tr((∇u)²)||₁≤||∇u||₂²=2Z. Hence ||H_far||∞≤C R^(−3)Z. Split S=S_near+S_far using fixed-radius ball averaging; the Cauchy average estimate gives ||S_far||∞²≤C R^(−3)Z. Splitting turning with |x+y|²≤2|x|²+2|y|², retain the near term and upper bound the far one. The normalized physical-time upper cost of the far pressure projection and far turning is bounded by

    C R^(-3) Z · K W₂ / W₃
    ≤ C R^(-3) (Z/M)^(4/3)
    ≤ C R^(-3),

using W₂≤(2Z)^(1/3)W₃^(2/3). Thus both far terms together can be paid by C T/R³ through all gaps and active periods. This closes these particular source terms without a bound on enstrophy, W₃, or near gradients. The two splits are independent linear decompositions of strain and pressure; near pressure is not inferred from near strain. A shrinking physical R would require a new integrability estimate.

## 3. What the high-set localization does and does not pay

Since ||S||₂²=Z, the high set {α>θ} has measure at most Z/θ². Dirichlet Sobolev on g gives ||∇g||²≥c(θ²/Z)^(2/3)W₃. Expanding ∇g and using the elementary two-term square bound gives

    6∫r²b|∇b|²
        ≥ (4/3)||∇g||² − (8/3)∫ b³|∇r|².

This is a genuine viscous localization cost, but with a weighted magnitude-gradient correction not controlled by the original unweighted energy identity. The remaining differential-strain quadratic is not sign-definite: its strain coefficient S−(θ+2b/3)I has negative trace wherever b>0. UNIFIED26's exact pressure/gradient completion works unchanged with α_+ replaced by b since ∇θ=0, leaving the high-set longitudinal pressure square and signed curvature/differential-strain cross term. MISMATCH28 excludes replacing that square by the global mismatch even on active data. Thus neither the small measure of the high set nor the finite energy clock pays the remaining high-set near pressure/turning and transverse viscous coupling by itself.

An independent exact pointwise control: the pressure-free periodic 2.5D field u=(sin y,0,sin x) has at the origin r²=2, α=0, ∇ω=∇S=0, and D_tα=1/2 by the exact vorticity/strain jet, including zero viscous terms there. The compact vector-potential cutoff preserves the local velocity jet, and the Hessian pressure defect is harmonic in the interior with global L²=O(L) from the fixed-width Poisson shell; its center is O(L^(-1/2)) by the harmonic mean-value estimate in a ball of radius ≳L. Thus an initially neutral alignment can begin to reform without nonzero current orientation or alignment gradients, even on smooth compact R³ data. This obstructs one instantaneous local payment law, not any finite-time mean or cumulative law.

Exact status: (i) quantified loss and source amount needed to rebuild the thresholded stock across a gap, (ii) unconditional finite far recovery budget, (iii) a local gradient-payment obstruction. Unresolved: bound the integrated signed near recovery with a per-full-datum constant through arbitrary gaps, without assuming the quantity under control. No global proof or new DNS.

## 4. Independent true inactive regeneration and energy-debit obstruction

The NEMESIS workstream verified an integrated control, stronger than positive residual at one instant: on the torus use the exact NS class u=(U(y,t),0,w(x,y,t)), p constant, U_t=νU_yy, w_t+U w_x=νΔw. Start with U=cos y, w=cos x+ε sin(x+y). Exact means P=ε/4 and D=1+2ε² give H<0 for small ε>0. Here q=ω·Sω=−U' w_x w_y and at ε=0, D_t q=sin²x sin²y. Moreover α_ε/ε is uniformly bounded (|U' w_x|/r²≤1/2), and tends to h=−sin x sin y cos(x+y)/(sin²x+sin²y) a.e. Using D_t(q_+³/r⁴)=3α_+²D_t q−2α_+³D_t(r²) and dominated convergence, the untruncated W₃'/ε² tends to 3∫h_+² sin²x sin²y>0. Thus K_* genuinely rises on a short smooth interval with H<0, not just its residual. Strict W₃'>0 and H<0 persist under large-box compactification: the pressure Hessian correction is O(L) in L² from the fixed-width Poisson shell and pairs with r²α_+² in O(L^(5/2)) versus the strict O(L³) bulk derivative. The independent SymPy check of the moments and q derivative passed. For a fixed such compact example a sufficiently small positive β also gives K_θ'>0 by continuity and M fixed; this is not a claim for every threshold.

Under exact fixed-ν NS scaling, ΔK_* scales λ, ΔE_loss and Δτ scale λ^(-1), the physical window length scales λ^(-2), and E₀ scales λ^(-1). So there is no uniform energy-ceiling-only proportional debit or finite clock modulus for regeneration (choose large λ for shorter clock and higher gain). This is a family of actual whole-space short intervals, not a recurrent same-flow obstruction or a refutation of per-full-datum bounds.
