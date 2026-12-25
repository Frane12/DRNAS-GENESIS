# Two-point geometric storage and exact mixed translation-viscosity balance

25 December 2026. **Exact jointly evolving positive storage on one smooth R³ NS trajectory; an explicit local obstruction to unconditional convexity; not global regularity.** Continues SIGNED-TWO-POINT-CRITICAL-PRESSURE-CLOSURE.md. Let x,x′ be two material positions, U=u(x,t), V=u(x′,t), y=x−x′, ρ=|y|>0, n=y/ρ, d=U−V, q=n·d, m=(U+V)/2, r=|U|, s=|V|, w=(r+s)/2, δr=r−s. The pair material derivative is D₂=∂t+U·∇_x+V·∇_x′. Each material map preserves volume; so does their product. Retain the whole pressure and viscosity of the same u. No imposed orientation or monotone refeeding.

## 1. Complete causal kinematics

From the full momentum equation let A=−∇p(x)+νΔu(x), A′=−∇p(x′)+νΔu(x′), δA=A−A′. Then

D₂ y=d,  D₂ρ=q,  D₂ n=(d−qn)/ρ,
D₂ d=δA, D₂ m=(A+A′)/2,
D₂ q=(|d|²−q²)/ρ+n·δA,
D₂ w=(ξ_U·A+ξ_V·A′)/2, D₂δr=ξ_U·A−ξ_V·A′,

where ξ_U=U/|U| and ξ_V=V/|V| at nonzero speeds. Use r_η=√(|U|²+η²), s_η analogously for rigorous norm derivatives if an endpoint vanishes, and let η→0. No new force or material reset.

Take a smooth nonnegative radial cutoff χ(ρ/ℓ(t)), equal to 1 on [0,1] and 0 on [2,∞), ℓ(t)>0. Then
D₂χ=χ′(ρ/ℓ)(q/ℓ−ρℓ′/ℓ²).
This is a genuine moving pair-boundary term; keeping a fixed ℓ on each interval is optional, not assumed.

## 2. Positive longitudinal pair stock and its exact cancellation

The prior pressure derivative kernel is ∂_l∂_i∂_j G(y), G=1/(4πρ). In the signed critical pressure work W_3=−∫|u|u·∇p, choose the near part by χ of the exact antisymmetric pair integral. The velocity-weighted difference has the exact decomposition
δh=|U|U−|V|V=w d+δr m.
Using the full derivative tensor contraction,

W_near = −c ∫∫ χ/ρ⁴ [
     w q(3|d|²−5q²)
   + δr m·(2q d+(|d|²−5q²)n)
] dx dx′,   c=3/(8π).

The pressure Hessian kernel K=(3nnᵀ−I)/(4πρ³) has one negative transverse eigenvalue type. Adding exactly I/(4πρ³) gives K_+=3nnᵀ/(4πρ³), positive semidefinite. This fixes a non-empirical coefficient for the positive geometric stock

**F_geo = (1/2)∫∫ χ w K_+:d⊗d = c∫∫ χ w q²/ρ³ ≥0.**

Differentiate under the product material flow:

F_geo′ = c ∫∫ ρ⁻³[(D₂χ) w q² + χ q² D₂w + 2χ w q n·δA]
       + c ∫∫ χ w q(2|d|²−5q²)/ρ⁴.

Adding the exact near pressure work to this derivative yields cancellation of the complete mean-speed angular q³ contribution and two of the three mean-speed q|d|² contributions, leaving the following signed identity (write B_cut, G_sep, G_speed, G_pressure, G_visc respectively):

**Y′+F_geo′+D_3 = W_far
 + c∫∫ (D₂χ) w q²/ρ³
 − c∫∫ χ w q |d|²/ρ⁴
 − c∫∫ χ δr m·[2q d+(|d|²−5q²)n]/ρ⁴
 + P_geo + V_geo.**

Here D_3=ν∫ |u|(|∇u|²+|∇|u||²). The pressure part induced in the positive stock is exactly

P_geo = −c ∫∫ χ/ρ³ [
 q²(ξ_U·∇p(x)+ξ_V·∇p(x′))/2
 + 2w q n·(∇p(x)−∇p(x′))
].

V_geo is the mixed viscous term in section 4. In particular the separation term is nonpositive when q>0 and nonnegative when q<0. Neither sign is assumed uniformly. The speed-difference/midpoint term remains signed and can cancel the other terms. Far pressure bound of the preceding note holds also for 1−χ (radial odd-kernel cancellation, support ρ≥ℓ). No far or weak-near estimate is added again on overlapping pairs. W_near here is the **full** near pair work, not the previously debited weak sector alone.

## 3. Finiteness and uniform small-distance behavior

Set z(u)=√|u| u. Proven pointwise (|U|+|V|)|d|²≤2|z(U)−z(V)|², hence w q²≤|δz|². For finite smooth time,
F_geo ≤ c∫_{ρ≤2ℓ} ρ⁻³ ||δ_y z||²₂ dy
      ≤ C ℓ² ||∇z||²₂ ≤ C ℓ² D_3/ν.
For the part ρ≤b of the same stock the bound is C b² D_3/ν as b↓0. All expressions are well-defined at each smooth time (no implicit spectral cutoff), and this is uniform in resolution. It does not bound D_3 itself near a potential singularity and therefore does not assert uniform F_geo through that time. Norm regularization adds at most Cη ℓ²||∇u||² to the stock and can be removed. The value ρ=0 is immaterial. Remaining acceleration, boundary and geometric terms have the appropriate first-order differences at smooth times; use the norm regularization and exact joint integration below to handle zeros of U,V.

## 4. Joint mixed viscous form: keep it exact before splitting

Let G_j=∂_j u(x), H_j=∂_j u(x′), k_j=n·(G_j−H_j),
w_j=(ξ_U·G_j+ξ_V·H_j)/2,
w_jj=[(|G_j|²−(ξ_U·G_j)²)/r + (|H_j|²−(ξ_V·H_j)²)/s]/2
for nonzero endpoints (use r_η,s_η first).

The common translation derivative ∇_x+∇_x′ leaves y,ρ,n,χ unchanged. Its square acting on U,V is respectively Δu(x),Δu(x′). Apply the chain rule to f(U,V)=w q² under this common translation, integrate by parts in the common center, and obtain the exact whole pair-viscosity contribution

**V_geo=−cν ∫∫ χ/ρ³ ∑_j [q² w_jj +4q w_j k_j+2w k_j²].**

There is no lost cutoff Laplacian: common translation leaves the relative-coordinate cutoff exactly fixed. The same calculation with separate endpoint diffusion yields mixed terms which combine to this exact expression. Pressure terms are retained in P_geo; no pressure or viscosity is reassigned as an independent energy budget. The expression is exact for positive η with wη and then in the limit. At U=0 or V=0 the nonnegative radial-direction Hessian term can be treated distributionally via that approximation; no arbitrary pointwise division by zero, no separate discarded defect. All other terms converge on a compact smooth strip; their bounds near ρ=0 use the relative differences and smoothness. Thus the integrated nonnegative Hessian component is the corresponding finite limit of the complete identity.

Complete the joint square algebraically, with w>0:

q² w_jj+4q w_j k_j+2w k_j²
= 2w(k_j+q w_j/w)² + q²(w_jj−2w_j²/w).

The cross term is a real coupling of mean speed variation and relative longitudinal gradient; it is not rotation, not an external source, and not a second accounting of viscosity. The angular speed-Hessian w_jj≥0, but the longitudinal speed-gradient term may have either resulting sign in the combination. Consequently pointwise nonnegativity of the entire mixed viscous form is NOT automatic.

## 5. Exact admissible local obstruction to monotone viscous storage

At a pair with n=e1, U=2e1, V=e1, hence w=3/2,q=1, take the j=2 spatial variations G_2=(2/3)e1, H_2=(4/3)e1, all other G_j,H_j=0. Both velocity gradients are trace-free, consistent with incompressibility. Then w_2=1, k_2=−2/3, w_22=0, and the square vanishes but the remaining Hessian is −4/3 exactly. Thus V_geo has a positive local viscous contribution to this weighted stock. This is not a negative physical kinetic-energy dissipation; the stock measures different information.

These jets are physically admissible smooth finite-energy initial velocity data on R³, not tensor entries prescribed independently: take the indicated affine divergence-free fields near two distinct centers, and produce compactly supported solenoidal extensions on disjoint balls by taking curl of cut-off vector potentials. For a divergence-free homogeneous polynomial v of degree m, curl(−x×v/(m+2))=v. Use m=0 for the constants and m=1 for the shear, cut off the vector potential equal to one near its center, sum the two curls. Then the exact values and first derivatives above are realized, and smooth local NS evolution exists. This only refutes pointwise nonnegative viscosity Hessian universally; it does not assert positive total V_geo or any singularity.

## 6. Why a simple convex extra pointwise storage cannot solve the mean-speed issue

A finite continuous jointly convex nonnegative density F(U,V) vanishing on the diagonal U=V is necessarily invariant under all common translations (U,V)↦(U+a,V+a). Proof: let z=(U,V) and h=(a,a). For 0<ε<1 use z+h=(1−ε)(z/(1−ε))+ε(h/ε), and convexity plus F(h/ε)=0. Take ε→0 to get F(z+h)≤F(z); reverse h for equality. Thus such a convex density depends only on the relative velocity. The mean-speed weight in wq² is essential to the signed pressure cancellation, but is not translation-invariant. A candidate convex completion that keeps real common-speed dependence and vanishes at identical velocities cannot exist as a globally convex finite pointwise pair density. A convex extra mean-speed-only density that fails to vanish on the diagonal would, with the same ρ⁻³ kernel, risk logarithmic divergence at small separations. It cannot simply be inserted as a free positive stock.

The additional physical coupling exposed by the exact completed square is the common speed gradient w_j against the longitudinal relative gradient k_j, and in the pressure ledger the simultaneous mean acceleration and δr midpoint response. To close it one must exploit actual time evolution and/or legitimate nonlocal or renormalized storage; static positive definiteness is ruled out for this proposed class. No new unproved convexity lemma is asserted.

## 7. Status and link to regularity goal

A concrete nonnegative finite pair storage, exact kinematic pressure cancellation, retained moving cutoff, and exact mixed viscous balance have been proved. A real separation term, a signed speed-mismatch term, P_geo, and the mixed V_geo remain coupled. They must be followed through arbitrarily many reactivations of the same solution. The critical ledger Y+F_geo is an alternative to, not a proof of, the requested J_++F differential inequality. The far part is closed using the previous critical estimate, but the signed joint remainder has not been bounded by a finite budget. No use of additional copies of D_3 or E dissipation. Global regularity remains open.
