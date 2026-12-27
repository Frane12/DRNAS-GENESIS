# Signed two-point critical pressure account: far and weak-geometric near sectors

25 December 2026. **Exact identities and closed partial sectors on R³, not a proof of global regularity.** Unforced, smooth, sufficiently decaying incompressible NS for ν>0. Use the Plan B critical ledger Y=∫|u|³/3, W_3=−∫|u|u·∇p, D_3=ν∫|u|(|∇u|²+|∇|u||²), so Y′+D_3=W_3. Distinguish this weighted viscous response from the unweighted energy debit νZ; do not treat them as independent new energy. Existing Fourier-record sectors retained. The approach below is an alternative exact pressure decomposition, not an additive use of an overlapping previous low-velocity mask.

## 1. Derive a fully signed two-point pressure work identity

Let G(y)=1/(4π|y|), K_ij=∂_i∂_j G off the origin and T_lij=∂_l K_ij. Distributionally p=∂_i∂_j G*(u_i u_j) in the decaying pressure gauge. Set U=u(x), V=u(x−y), d=U−V, h(U)=|U|U, n=y/|y|, ρ=|y|. Since div u=0, both cross terms involving a fixed u(x) convolved with T cancel exactly and the constant term vanishes. The product of two velocity differences vanishes to second order at y=0, so the derivative-of-local-delta term is zero and integration by parts across an excluded small sphere has vanishing boundary (order ρ). At infinity |T|≤Cρ⁻⁴ and the smooth finite-energy field gives convergence. Thus for smooth decaying fields,

∂_l p(x)=∫ T_lij(y)d_i d_j dy.

This is the global derivative version of the established pressure-increment representation; see P. Constantin, *Local formulae for the hydrodynamic pressure and applications* (2014), DOI https://doi.org/10.1070/RM2014v069n03ABEH004896, author's preprint https://arxiv.org/abs/1309.5789. The following symmetrized critical work estimate is derived directly here. No originality claim is made for pressure increment formulas.

Apply the exchange (x,y)↦(x−y,−y) before bounding: d reverses, T is odd, and h(U) exchanges with h(V). Adding both representations gives the exact signed pair work

**W_3=−(1/2)∫∫ δh_l T_lij(y)d_i d_j dxdy,  δh=h(U)−h(V).**

Explicitly
T_lij d_i d_j = (3/(4πρ⁴)) [2(n·d)d + (|d|²−5(n·d)²)n]_l.

Set the actual signed coefficient
γ(x,y,t)=δh·[2(n·d)d+(|d|²−5(n·d)²)n] / ((|U|+|V|)|d|³)
where the denominator is nonzero (0 otherwise). Then |γ|≤8 by |δh|≤(|U|+|V|)|d|. This is the signed full cubic increment geometry, not an independent fitted parameter. Under the pair exchange γ is invariant. For instance, if relative velocity d is transverse to n and the speeds |U|,|V| coincide, δh is proportional to d and the contraction vanishes exactly even for large increments. Longitudinal and transverse pieces can compensate in other configurations; no predetermined pointwise sign.

## 2. All remote pair contributions are controlled by the original energy clock

Fix any time-dependent radial scale ℓ(t)>0. Split the exact signed pair integral into ρ≥ℓ and ρ<ℓ; there is no derivative of ℓ because this is an algebraic work split at each instant, not differentiating a moving storage. In the remote part expand δh_l d_i d_j. The two pure one-end terms h(U)_l U_i U_j and −h(V)_l V_i V_j give zero upon integration in y of the odd kernel over the symmetric remote domain; x integrals independent of y. This must occur BEFORE absolute values. All six mixed terms are bounded in magnitude by a fixed constant times |U|³|V|+|U|²|V|²+|U||V|³. Let M_ℓ(y)=C|y|⁻⁴ 1_{ρ≥ℓ}. Its L² norm is C′ℓ^(-5/2). Young and Cauchy–Schwarz give

∫|u|³ (M_ℓ*|u|) ≤ ||u||₃³ ||M_ℓ||₂ ||u||₂,
∫|u|² (M_ℓ*|u|²) ≤ ||u||₃² ||M_ℓ||₂ ||u||_{12/5}²
                             ≤ ||u||₃³ ||M_ℓ||₂ ||u||₂.

The middle inequality uses Young L² * L^(6/5)→L³, and interpolation ||u||_(12/5)²≤||u||₂||u||₃. Hence

**|W_far(t)| ≤ C ℓ^(-5/2) sqrt(2E(t)) Y(t).**

Choose ℓ(t)>0 by ℓ^(-5/2) sqrt(2E)=Z (with a fixed consistent reference-unit factor if necessary). For a nonzero smooth finite-energy field E,Z>0. The whole remote contribution, at every strength and orientation, is bounded by C Z Y. Its Gronwall exponent is finite over the entire smooth lifetime by ν∫Z≤E0. No monotonicity of pressure or scale-by-scale cascade is assumed. The cancellation created the mixed convolution estimate, which would have been lost by taking absolute values of individual pure one-end contributions. This sector is now closed in the critical account.

## 3. Near interactions: actual geometric efficiency and exact weighted viscous absorption

Use z(U)=|U|^(1/2)U. For any vectors a,b,
|z(a)−z(b)|² ≥ (1/2)(|a|+|b|)|a−b|².
Proof: let r=|a|,s=|b| and c=cos∠(a,b). The difference of the two sides is affine in c. At c=+1, the inequality follows from |r^(3/2)−s^(3/2)|≥sqrt(max(r,s))|r−s| and max(r,s)≥(r+s)/2. At c=−1 it follows from (r^(3/2)+s^(3/2))²≥(r+s)³/2 by convexity. Hence it holds for all c including coincident or zero vectors. Also exactly a.e.
||∇z(u)||²₂ = ∫ |u| [|∇u|²+(5/4)|∇|u||²] ≤ (5/4)D_3/ν.
The formula follows by differentiating z, using u·∂_j u=|u|∂_j|u|, and regularization at zeros.

Partition the near region by the **actual signed contraction efficiency**:
weak if |γ||d|≤m_t(ρ), strong complementary if |γ||d|>m_t(ρ),
where m_t≥0 is any deterministic or trajectory-dependent radial envelope with ∫_0^ℓ m_t(ρ)dρ ≤ κν. Examples: m=κν/ℓ on 0<ρ<ℓ, or m=κν/[ρ(1+log(ℓ/ρ))²], including logarithmically many small scales. The latter integral equals κν exactly. These are masks in the exact identity, not assumptions on the full fluid. Thus even a large |d| can be admitted to the weak sector if the actual angular cancellation makes |γ| small. On the weak region the absolute value of the already symmetrized work integrand is bounded by C m_t(ρ)|δz|²/ρ⁴. From the translation estimate ||δ_y z||₂²≤ρ²||∇z||₂², spherical integration gives

**|W_near,weak| ≤ C ||∇z||₂² ∫_0^ℓ m_t(ρ)dρ ≤ C′κ D_3.**

Choose κ≤ε/C′ once so this uses at most εD_3 (0<ε<1). This closes all these weak-geometric interactions at once, independently of scale count, signed episodes or orientation. It does not assert that every near interaction is weak; the complementary strong pairs retain their exact signed work. There is no element of monotone self-braking in this estimate.

## 4. Complete critical feedback budget with only one debit

For any compact smooth time interval, the pair split W_3=W_far+W_near,weak+W_near,strong is exact. Combining the closed sectors gives

Y′+(1−ε)D_3 ≤ C Z Y + W_near,strong,

where W_near,strong retains its actual sign in the pair formula and is never replaced by its positive part. Multiply by q(t)=exp(−C∫_0^t Z), which is uniformly bounded below by exp(−CE0/ν), to obtain the cumulative account

q(t)Y(t)+(1−ε)∫_0^t q D_3 ≤ Y(0)+∫_0^t q W_near,strong.

This uses only ε of D_3 once, preserves rest, and controls remote work by the original finite energy clock only. The remaining sector is precisely close, geometrically effective strong velocity increments, with the full signed pair interaction. Neither the low-speed pressure-gradient split of Plan B nor earlier J_r spectral debit is to be added to this one across overlapping contributions as independent dissipation. This new partial estimate does not bound the strong signed cumulative term.

If this remaining signed cumulative contribution were bounded above uniformly up to a finite time, Y=||u||₃³/3 would be bounded and the published ESS endpoint regularity theorem would exclude loss of regularity. Conversely a potential singularity must have unbounded cumulative strong signed pair pressure work in this representation. This is a genuine narrowed class, not a replacement of the remaining obstruction by an allegedly proved bound. Prior source: Escauriaza–Seregin–Šverák (2003), https://doi.org/10.1070/RM2003v058n02ABEH000609.

## 5. Requested J+ nonnegative functional: verify sufficiency and exact algebraic candidate, not claimed closed

J_+(t)=∫_0^t H_+²/Z³, Z′=2H. If a genuine nonnegative absolutely continuous stock F(t) satisfied (J_++F)′≤C Z uniformly on every compact interval before a possible singularity (C independent of the endpoint), integration would give J_+(t)≤F(0)+CE0/ν. Then
log(Z(t)/Z0)≤2∫_0^t H_+/Z≤2 sqrt(J_+(t) ∫_0^t Z)≤2 sqrt((F(0)+CE0/ν) E0/ν).
This is a uniform enstrophy bound. With E bounded and H¹ controlled, standard local H¹ strong-solution lifespan depends only on the norm and ν, so the solution can be extended past any finite maximal smooth time. No assumption of existence through that time. A bounded J_r/(1+L²) also suffices by the already proved record-block contradiction. Sufficiency is algebraic; existence of F with required differential inequality is **not** shown here.

For reference the exact nonnegative time-tangent/heat stock is S_+/(4ν Z²), S=νH+W=(||b||²−ν²||Δu||²)/2, W=||u_t||²/2. With w=u_t, S′=ν<−Δu,w_t>−∫w·S_strain w. The positive part is essential; when H>0, S>0 and
(J_++S_+/(4ν Z²))′=S′/(4ν Z²)−WH/(ν Z³).
When H≤0, the exact derivative has its own normalization refeeding term; it cannot be discarded. For record-only J_r and nondecreasing M, the stock S_+/(4ν M²) instead gives the exact entire-history identity
(J_r+S_+/(4ν M²))′=1_{S>0} S′/(4ν M²)−1_A WH/(ν M³).
This is an algebraic consolidation of the previously examined tangent ledger, not proof of a bounded signed source. The raw S′ may be positive and requires real dynamical control. Critical pressure pair estimate is an alternative analytically narrowed route and does not by itself establish the requested J_+ functional inequality.

**Status:** exact pair geometry, all far interactions and weak-geometric near interactions now closed in critical pressure ledger. Nonmonotone strong near pressure response and dense active spectral cumulative source remain open. No proclamation of global regularity.
