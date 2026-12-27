# General convex concentration/Fisher identity and actual cusp heat dynamics

Status: PROVED exact signed general identity; PROVED actual short-time shear-heat compensation on periodic domain for near-cubic cusp. OPEN full localized R³ and same-history critical cumulative feedback. No new J_E/A or D3. This does not rescue the disproved amplitude-only inequality by changing a constant.

Use notation from prior covariance/Fisher note: normalized ρ=|ω|²/Z, f=(ω·q−ν|∇ω|²)/Z, k=∫f, g=f−kρ, q=Sω, D_tρ=νΔρ+2g, f equation D_tf=νΔf+𝒯−2kf with actual 𝒯. For convex smooth h, b=h', a=h''>0, B=∫ρb, C=∫b g and I_a=∫a(ρ)|∇ρ|². All exact identities on smooth prefixes; finite pairings and spatial cutoff limits justified, no future uniform higher norms assumed.

## General identity, not a patched scalar estimate

Direct product rule and material gradient commutator give pointwise
 (D_t−νΔ)[a(ρ)|∇ρ|²]
 =2a' g|∇ρ|²+4a ∇ρ·∇g−2a ∇ρ·S∇ρ
   +ν[−2a|Hessρ|²−4a'∇ρ·Hessρ∇ρ−a''|∇ρ|⁴].
No discarded pressure/strain term. Completing purely algebraically,
 −2a |Hessρ|²−4a'∇ρ·Hessρ∇ρ−a''|∇ρ|⁴
 =−2a |Hessρ+(a'/a)∇ρ⊗∇ρ|²+(2a'^2/a−a'')|∇ρ|⁴.
The earlier covariance law's mixed terms −ν∫a'g|∇ρ|²−2ν∫a∇ρ·∇g cancel against ν I_a'/2, for any such a. Thus J=C+ν I_a/2 obeys
 J'=∫(b−B)𝒯−4k C+2∫a g²−ν∫a∇ρ·S∇ρ
    −ν²∫a|Hessρ+(a'/a)∇ρ⊗∇ρ|²+(ν²/2)∫(2a'^2/a−a'')|∇ρ|⁴.
Actual centered pressure, mean drift, variance, strain and diffusion all persist. No nonnegative J assumption. If ρa≤1, then I_a≤4A/Z; existing record weighted counterpart uses the same weighted energy ownership.

For the previously proposed two shifted power mixture a=(ρ+ε)^(-p)(ρ+β)^(-(1−p)), 0<p<1, β>ε>0, exact
 2a'^2/a−a''=−a p(1−p)[1/(ρ+ε)−1/(ρ+β)]²≤0.
This is a real additional negative curvature in the SAME functional, not a new dissipative debit. Nevertheless ρ→∞ gives a∼1/ρ, a'/a∼−1/ρ and extra curvature ∼−const/ρ⁵; amplitude-only contribution 2a g_a²=ν² a|∇ρ|⁴/(8ρ²) scales as ρ^-3. Thus high-density obstruction remains. For a fixed smooth flat compact probability density profile ρ0 with amplitude/Hessian scalar ratio >8 (near-cubic construction from previous note), mass-preserving ρ_λ(x)=λ³ρ0(λx) gives, after division by λ⁴, limiting main square ∫ρ0|Hess logρ0|² and amplitude term (1/8)∫ρ0|∇logρ0|⁴, with extra curvature vanishing by dominated convergence (bounded by integrable |∇ρ0|⁴/ρ0³). These are scalar states, not full NS trajectories. A fixed altered convex weight does not solve high-density feedback.

## Original violating interface under actual heat shear

Use a periodic coordinate x and periodic transverse coordinates of area one. Genuine full 3D NS shear u=(0,U(x,t),0), ω=(0,0,w(x,t)), w=U_x and zero spatial mean for periodic U. Nonlinear advection is identically zero, pressure spatially constant, w_t=νw_xx. In particular q=Sω=0, p_st=0, ∇ρ·S∇ρ=0, ∇ω:(∇ω A_mat)=0, and exact
 𝒯=2ν²(w_xx)²/Z, k=−νA/Z,
 g=−ν(w_x)²/Z−kρ.
This is an actual NS solution class, not arbitrary independently chosen density evolution. A smooth mean-zero wδ with cusp near x=0 can be constructed equal to a0^(1/2) x^(3/2) on 2δ≤x≤1 (use smooth zero transition on [δ,2δ], fixed smooth cutoff farther away), plus a smooth opposite-sign compensating bump separated from the cusp. Then Zδ→Z*>0, Aδ bounded uniformly. Constants and normalization include the remaining bump; define aδ=a0/Zδ, so ρ=aδ x³ on cubic interval. We evaluate ORIGINAL regularized logarithmic h_ε=(ρ+ε)log(1+ρ/ε)−ρ, a=1/(ρ+ε), ε=δ³ fixed for that solution (no tuning during evolution).

At t=0 on the cubic band, as δ→0:
 g=−(9νaδ/4)x+O(x³),
 |w_xx|²/Z=(9aδ/16)x^(-1).
Hence the standalone amplitude/Hessian pair has leading integrals
 2∫g²/(ρ+ε)=(81ν²aδ/8)log(1/δ)+O(1),
 −ν²∫(ρ+ε)|∇²log(ρ+ε)|²=−9ν²aδ log(1/δ)+O(1).
Their sum is POSITIVE (9ν²aδ/8)log(1/δ)+O(1), so the original scalar inequality indeed fails on this actual local density profile. The centered higher viscous source is different:
 B=∫ρ b=log(1/ε)+∫ρ log(ρ+ε), with last integral uniformly bounded on the fixed periodic domain.
 On cubic band b−B=3log x+O(1)+O((δ/x)³).
 Therefore
 ∫(b−B)𝒯=−(27ν²aδ/16)log²(1/δ)+O(log(1/δ)).
The low-density high-curvature part of actual diffusion is correlated negatively with normalized concentration. This dominates the positive logarithmic amplitude/Hessian defect. The mean drift −4kC stays O(1): k bounded, and C=∫(b−constant)g since ∫g=0, cubic g~x while log x integrable. The strain term is identically zero.

The regularized lower transition contributes O(1) to standalone amplitude/Hessian terms (w~δ^1.5, w_x~δ^.5, w_xx~δ^(-.5), transition length O(δ); ε=δ³) and at most O(log(1/δ)) to centered viscous T. The fixed smooth cutoff/bump and their flat tails have no log² divergence; with fixed derivatives and finite log-derivative weighted moments they contribute at most O(log) to centered source. Consequently original full J'(0)<0 for sufficiently small δ, despite amplitude-only violation. There is no contradiction: the exact centered higher viscous redistribution supplies the missing dominant term, rather than a universal change of constant in the standalone estimate.

## Finite-time actual smoothing, not assumed permanent sign

The same shear evolves by the exact heat semigroup. At cusp scale x=δ y, t=δ² τ/ν with τ in any fixed bounded positive interval, local profile rescales to the heat diffusion of the smooth regularization of y_+^(3/2); physical smoothing of curvature is explicit. On the outer cubic region Lδ≤x≤1/2 for fixed sufficiently large L, standard Gaussian convolution of w,w_x,w_xx gives for j=0,1,2
 ∂x^j w(t,x)=a0^(1/2) ∂x^j x^(3/2) [1+O(δ²/x²)]
uniformly for bounded τ, with constants depending on that τ bound and initial fixed cutoff. Indeed Taylor-expand the local smooth power profile on |y−x|≤x/2, odd Gaussian moment cancels and second correction is O(νt/x²); the complement near the cusp/remote cutoff is exponentially small in x²/(νt) (w_xx bounded by Cδ^(-1/2) on the smoothed inner support). Derivatives commute with heat flow, so no numerical tangent is substituted. Inner region length O(δ), w_xx=O(δ^(-1/2)) by heat convolution, giving bounded squared integral; multiplying by b−B costs at most O(log(1/δ)). Negative-side cusp heat tail on scale δ similarly has bounded squared integral, and far fixed smooth regions have uniform derivative bounds. Z(t) changes only O(δ²), since A decreases under heat and A(0) bounded. The same outer-band leading log coefficient and negative log² coefficient therefore persist for bounded multiples of the initial cusp diffusion time, with O(log) errors. This is a true short-time dynamic compensation in the original nonlinear ledger (here specialized to shear), not a claim for arbitrary later times or arbitrary growing 3D configurations.

For finite-energy R³ one must separately construct localized divergence-free velocity and control all cutoff/pressure interactions. Periodic shear itself is not a finite-energy R³ proof. A remote actual growing packet may alter weighted covariance, pressure and normalization; their signed contributions must be computed, not assumed negligible. This result identifies a concrete compensation mechanism to measure, not universal self-braking. The full 3D same-history recurring covariance/pressure problem stays open.

## Secondary restricted scalar cancellation, not replacement of dynamics

For context only, general a can make the extra curvature exactly pay the isolated amplitude square on a prescribed finite density band without positive curvature elsewhere. Let x=logρ, s(x)=−ρ a'/a, choose s=1/(1+exp(−T(x))) with smooth nondecreasing T, 0≤T'≤1, T=0 on chosen finite band, T'=1 on far tails. Then
 2a'^2/a−a''=(a/ρ²)(s²−s+s_x)=−a s(1−s)(1−T')/ρ²≤0.
On plateau s=1/2 the coefficient is exactly −a/(4ρ²), paying the amplitude-only +ν²a|∇ρ|⁴/(8ρ²) in J'. Integrate a'/a=−s/ρ and choose multiplicative normalization with ρa≤1 (ρa increasing to finite limit, high tail ∼constant/ρ, low tail finite smooth). This leaves all mixed stretching/orientation terms and density outside fixed band. Any adaptive shift needs its extra a_t and h'_t terms and cannot claim a uniform bound without them. Not used in the actual original heat result above, nor as proof of I_b closure.

GLOBAL REGULARITY — OPEN.
