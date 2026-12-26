# Critical longitudinal amplitude convex viscosity: exact product Hessian and bounded mixed sectors
CAP=1 fixed soft speed map, actual high positive-excess amplitude W_n. Exact product Hessian includes real mixed sign, convex threshold boundary, and several uniform auxiliary mixed-gradient subshares. This is NOT a full product-convexity claim, NOT the complete tensor R_rem, and no new D3 debit.

## 1. Actual endpoint variables, full material and common-X derivatives
Let U,V,d=U−V, ρ,n,q=n·d,z=d−qn,b=−q/ρ, W=W_n=(κ+3)∫₀¹ f_n(V+θd)dθ, f_n=nᵀDh_c n, h_c(u)=|u|²u/(|u|+1), κ=1/4. The fixed cap Hessian PSD is proved in ANCHORED-CAPPED-AMPLITUDE-CONVEX-VISCOUS-FEEDBACK.md. Hold n, CAP and high threshold L_j(t) fixed under common X derivative. E=(W−L_j)_+, same actual high threshold L_j∼s^-δQ^.5 used in amplitude viscous action. Endpoint coordinate Y=(U,V)∈R^6, q linear in Y at fixed n, H_E=Hess_Y E. H_E nonnegative including positive convex threshold measure δ(W−L_j)∇W⊗∇W (smooth convex approximation).

Actual longitudinal critical-excess stock density is q² E/ρ³. In full pair material derivative,
D(q²E/ρ³)=ρ^-3[2qE Dq + q² 1_{W>L}(DW−L_j')+3b q²E],
Dq=|z|²/ρ+n·δa,
DW=(κ+3)[2(Dn)ᵀ𝓗 n+nᵀD𝓗 n], Dn=z/ρ, 𝓗=avg Dh_c along velocity chord, D𝓗=avg D²h_c[aθ].
If cap moves include additional explicit ∂_c W c′, not assumed zero in such alternative; theorem here fixed CAP=1. Kinetic radial cutoff derivative D K_j=χ′qρ^-3−3χqρ^-4 or equivalent use of 3b term, never both for same factor. Original monotone exterior selector ζ′ and all other moving stock masks would enter if differentiating them. Generic full tensor B differs from W q² by explicit z-cross terms; this auxiliary longitudinal stock does not replace full original master.

## 2. Exact full product Hessian, boundary and common diffusion
For endpoint tangent ξ=(ξ_U,ξ_V), Dq=n·(ξ_U−ξ_V), exact product Hessian
H_{q² E}[ξ,ξ]=q² H_E[ξ,ξ]+4q(Dq)(DE[ξ])+2E(Dq)^2.
Inside E>0 complete square
=2E(Dq+q DE[ξ]/E)^2+q² H_E[ξ,ξ]−2q²(DE[ξ])²/E.
At E=0 use undivided formula; convex threshold measure q²δ(W−L)∇W⊗∇W is nonnegative, mixed DE has no delta. For common X gradients ξ_i=(∂_i U,∂_i V), exact actual viscosity
D_ν(q²E)=ν Δ_X(q²E)−νΣ_i H_{q²E}[ξ_i,ξ_i].
Under original radial χ_jρ^-3 and shell-only ζ_j, integrated Δ_X term vanishes by compact approximation on smooth strips. Thus the product viscosity contains negative q² H_E and 2E|∇q|², plus mixed signed −4q ∂q∂E. There is NO assertion of full negative viscosity or product convexity. Any additional X-dependent selector would generate its true integration-by-parts derivative; below we split the already obtained local Hessian integrand, not differentiate such masks.

Product convexity fails even for arbitrarily small nonzero q in CAP=1. On actual exact scalar axis with signed positive m≫1 and fixed small q, W=(κ+3)avg h_s′(m+(θ−1/2)q), h_s(s)=s³/(s+1). h_s″→2, h_s‴=6/(s+1)^4, h_s^(4)=−24/(s+1)^5. Hence at large m, W_m→2(κ+3), W_mm=O(m^-4), W_q=O(q m^-4), W_mq=O(q m^-5), W_qq=O(m^-4). For F=q²(W−L) at fixed L and high excess, m,q Hessian entries F_mm=q²W_mm, F_mq=2qW_m+q²W_mq, F_qq=2(W−L)+4qW_q+q²W_qq. Determinant divided by q² tends −4[2(κ+3)]²<0 as m→∞. This is an exact algebraic counterexample to product convexity, not a fluid singularity witness. Hess E alone cannot generally absorb DE²/E, especially near threshold.

## 3. Direct actual mixed-gradient sectors on existing adaptive pair radii
For high E>0, endpoint derivative of W uniformly bounded, hence |∂E|≤C(|∇U|+|∇V|). Actual |q|≤|d|. At fixed y, by Hölder,
∫_X |q||∂q||∂E|≤C ||d||₆ ||δ∇u||₂ ||∇u||₃≤C ρ² Z^(1/4) A2^(5/4).
Use ||d||₆≤Cρ√A2, ||δ∇u||₂≤ρ√A2, ||∇u||₃≤C Z^.25 A2^.25. On existing adaptive small pair shells r_j≤R_pair≤C d_eff and actual A2≤C_* Z³ (fixed C_*), this is ≤C r_j² Z A2. Sum r_j²≤C d_eff² then d_eff² ZA2≤C(Z+a), existing clocks. Thus mixed term ABSOLUTE uniformly bounded on this actual sector, without assuming all times satisfy it. This includes arbitrary high excess and threshold proximity; no division. No separate critical dissipation debit.

On the complementary actual sector of adaptive small pair shells where E≥η W (η>0 fixed) and W≥K_* sqrt(A2/Z), retain the completed square and H_E term exactly. The potentially positive viscosity residual is bounded by
2q² |∂E|²/E ≤ C_η |d|² (|∇U|²+|∇V|²)/W.
At fixed y use lower W threshold, ||d||₆²≤Cρ² A2, ||∇u||₃²≤C Z^.5 A2^.5: integral ≤C ρ² Z A2. Same geometric shell/time sum. This is an upper bound of the mixed-square LOSS only, not a claim that mixed term is absolute without square. Negative terms retained once in this auxiliary stock; no reuse in original master. These two sectors may be chosen disjoint by excluding the first from second.

## 4. Genuine energy-paid near-small-q sector via finite convex amplitude viscous action
For CAP=1, the already proved Hess f_n is not only PSD: it obeys uniform lower bound c(1+r)^−4 I. To see from exact radial/tangent matrix in capped convexity note: normalized by e''=2/(1+r)^3, for r≥2 radial diagonal A≥3/(1+r), tangent along projected n D≥1, offdiag B²=4s(1−s). With C=3(r+2)(r+1)/2 in D, Schur A−B²/D≥3/(1+r)−4/C≥c/(1+r); |B/D|≤1. Complete square to bound minimum eigenvalue ≥c/(1+r). Perpendicular tangent eigenvalue ≥e''. On compact r≤2 exact positive determinant and continuous positive extension at v=0 give uniform positive minimum. Thus claimed cap Hessian lower bound.

For endpoint chord, |V+θd|≤2w and ∫₀¹ |(1−θ)ξ_V+θξ_U|²≥(1/6)(|ξ_U|²+|ξ_V|²), so
H_W≥c(1+w)^−4 I_6, |∇_Y W|≤C.
Inside E>0, H_E=H_W and DE=DW, giving |DE[ξ]|≤C(1+w)^2 sqrt(H_E[ξ,ξ]).
Select the actual near-small-q sector |q|(1+w)^2≤K_* s_j^δ, δ>0, on high E>0 (and if combining previous sectors take their complement). Then
|q ∂_i q ∂_i E|≤C s_j^δ |∂_i q| sqrt(H_E[ξ_i,ξ_i]).
Use the previously PROVED finite convex amplitude viscous action (ANCHORED-CAPPED-AMPLITUDE-CONVEX-VISCOUS-FEEDBACK.md) ∫νΣ ζ_jK_j H_E[ξ_i,ξ_i] finite, including threshold distribution. Its nonnegative integrand may be restricted to the actual selected subset; this is using an independently proved norm bound, not subtracting another copy of viscosity from master. Cauchy in pair/time, shells and i gives mixed absolute integral bounded by product of that finite norm and
(∫νΣ ζ_jK_j s_j^(2δ)|∇_X q|²)^1/2 ≤C(∫Z Σ s_j^(2δ))^1/2,
since |∇q|=|n·δ∇u| and shell normalization finite. This bound works on all pair shells, independent of A≤C Z³ or adaptive radius, and includes near q=0 without dividing. It does NOT control the complement where q weighted by high amplitude is large. No extra physical D3 budget.

## 5. Exact axial relative viscosity sign and near-axis defect
At exact d=q n, common endpoint mean m can be any vector: W(m,q n)=avg f_n(m+(θ−1/2)q n) is convex and even in q, so q W_q≥0. On exact scalar axis m∥n, rotational symmetry at those endpoints gives W_z=0 and W_{m,⊥}=0, without assuming transverse COMMON X derivatives vanish. Thus on high sector DE=W_{m,∥} Dm_∥+W_q Dq; the relative mixed portion 4q W_q (∂q)^2 is nonnegative Hessian contribution (negative viscosity). Common longitudinal cross still indefinite as determinant witness shows.

For actual near-axis m=m_∥n+m_⊥, d=q n+z, fixed CAP Hess f globally bounded (by explicit formula), so Lipschitz derivative comparison yields |W_q(m,q,z)−W_q(m,q,0)|≤C|z| and |W_z|+|W_{m,⊥}|≤C(|m_⊥|+|z|) by comparison to exact axial m,z. The signed defects in mixed term are therefore bounded by C |q|(|m_⊥|+|z|)(|∇U|²+|∇V|²). On actual mask product ≤s_j^δ these transverse/relative defects have finite absolute shell/time bound from ∫Z. No division by q,z or forced angular response. This controls only defects, retains nonnegative axial relative part, and does NOT close common longitudinal cross. In full space exact axis measure-zero is not a master integral proof.

## 6. Status and reserve
These are rigorously bounded actual subshares of the mixed term in the AUXILIARY longitudinal q² excess convex amplitude viscosity. Complete stock still has material pressure and gap acceleration, orientation, threshold/cap and radial production; terminal q²E/ρ³ may be unbounded. The original full tensor critical master and existing pressure/viscosity allocations are not replaced by this product square. To enter any of these estimates into original R_rem would require exact matching of longitudinal/transverse curvature, receiver/source masks, and already retained common viscosity square. No separate ¾D3 debit, no double allocation of old square, no universal sign, no global closure.