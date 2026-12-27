# Independent all-mask critical variance absorption addendum

27 Dec 2026. **DOKAZANO**: actual-product normalization gives a uniform nonnegative variance reaction across every physical mask on any hypothetical finite singular trajectory outside the already regular invariant basin. **OTVORENO**: actual projected source control and its transfer into global continuation. No fresh J_E/A or reserved ¾D3 is spent.

Notation and full common tensor audit are in INDEPENDENT_RECORD_NORMALIZED_VARIANCE_ABSORPTION_AUDIT.md. Work on genuine nontrivial classical preterminal prefixes in R³, ν>0. Raw U,Z,A,p,c,K,χ,V and log-energy clock s=log(U0/U), ds=2νc dt as there. The exact centered variance equation is

    V_s+(K+χ)V+(1/c)||∇v||²=(1/(νc))⟨∇v,F_⊥⟩.

The same tensor F_⊥ is used, not a vector L² Young bound: F=∇π⊗ω+2νΣ_j∂_j u⊗∂_jω, row-gradient projection followed by subtraction of G=∇L^(−1)ω component; ||G||²=U, ⟨∇v,G⟩=0. All shared terms retained. This projection is well-defined on each compact smooth nonzero prefix.

## 1. Actual-product critical normalization, no running maximum

Here R is DIFFERENT from the record-normalized R in the previous note:

    B=UZ,   R=B/ν⁴,   ζ=U² V/(2ν² Z³),
    X=R⁴ ζ = d_X V,   d_X=U⁶ Z/(2ν^18).

All R,ζ,X dimensionless. Indeed U⁶Z V has length^36 time^−18, the dimension of ν^18. Other notations unchanged. Since (logU)_s=−1 and (logZ)_s=χ,

    (log d_X)_s=−6+χ,
    X_s+(6+K)X+(d_X/c)||∇v||²=(d_X/(νc))⟨∇v,F_⊥⟩.

This removes the growth χ exactly on ALL states, no record mask, regardless of sign of Y or χ. It introduces no moving-record boundary term.

Split the SAME diagnostic gradient term in half and complete the second half exactly:

    X_s+(6+K)X+D_half+S_X=Q_X,
    D_half=(d_X/(2c))||∇v||²,
    S_X=(d_X/(2c))||∇v−F_⊥/ν||²≥0,
    Q_X=(d_X/(2ν² c))||F_⊥||².

By v⊥ω and q=div(u⊗ω), V=−⟨∇v,u⊗ω⟩ and V²≤C_u Z^(3/2)A^(1/2)||∇v||² with C_u=C_S³ (or a proved larger constant), as in the preceding note. Here the exact denominator is

    2c d_X Z^(3/2)A^(1/2)
      =B^(9/2) sqrt K /ν^18 = sqrt K R^(9/2).

Hence

    X_s+(6+K)X+ X²/(C_u sqrt K R^(9/2)) +S_X ≤ Q_X.     (1)

No upper K bound, record restriction or lower U bound is assumed.

## 2. Transformation gives actual all-mask variance response

Let h(X)=(1+X)^(1/3)−1, h′=1/[3(1+X)^(2/3)]. Because there is no moving R multiplier in h, multiply (1) directly:

    h_s + h′[(6+K)X+X²/(C_u sqrt K R^(9/2))+S_X]
      ≤ h′ Q_X.                                        (2)

For X≥1, the three-term AM-GM inequality gives

    K+X/(C_u sqrt K R^(9/2))
      ≥ 3[X/(2C_u R^(9/2))]^(2/3).

Thus the physical coefficient of X after multiplying h′ is at least c_high R^(−3), c_high=2^(−4/3)C_u^(−2/3). Multiply X=R⁴ζ to see a reaction ≥ c_high R ζ. For 0≤X≤1, use h′6X≥2^(1/3)X=2^(1/3)R⁴ζ. Hence the exact inequality

    h_s + min{c_high R, 2^(1/3)R⁴} ζ + h′ S_X ≤ h′ Q_X. (3)

This is valid at every nonzero smooth state, not just active product records. The coefficient might degenerate at R→0 on general regular flows; no lower bound for arbitrary data is silently imposed.

## 3. Already regular invariant basin and conditional uniformity

Recall the previous rigorously derived Bessel bound for actual K and raw norms, with its fixed valid C_B:

    p/(m+c) ≤ C_B B^(1/4) K^(1/4) sqrt(K−1)/(K+1)
             ≤ (C_B/2) B^(1/4).

The last step follows by squaring (K+1)^2−4 sqrt(K)(K−1)=(K−2 sqrt K−1)^2≥0. Here m=A/Z; tuple K≥1, m+c>0. The product derivative is exactly B_t′=2B[p−ν(m+c)]. Consequently B≤B_*=16ν⁴/C_B⁴ is an invariant basin; use positive-part comparison on compact smooth prefixes since the RHS upper bound 2(m+c)B[(C_B/2)B^(1/4)−ν] is locally Lipschitz in B around the positive threshold and vanishes there. (The threshold B_* in this paragraph denotes a fixed basin radius, not the running maximum B* of the previous note.)

Once that basin is reached, uniform B implies ||u||₃≤C_S^(1/2)B^(1/4), so the established ESS endpoint regularity theorem precludes finite maximal singular time. Thus on ANY hypothetical finite singular history,

    R(s)>R_*=16/C_B⁴>0 for all its nonzero preterminal states.

This lower bound is not an assumption of positive lower U, nor an assumption of bounded K, nor a claim that arbitrary solutions enter the basin. It follows conditionally by eliminating the already regular alternative. Insert it into (3):

    h_s + c_* ζ + h′ S_X ≤ h′ Q_X,
    c_* = min{c_high R_*, 2^(1/3)R_*⁴} >0.             (4)

This gives a uniform all-mask reaction on any still-hypothetical singular history, including arbitrary product falls and renewals. It does not impose a record-growth mask.

## 4. Scope and connection to centered alpha weight

On the earlier signed alpha active mask χ>b≥1, a0=U/(2νpZ²) and p=νc(K+χ). The exact relation is

    a0 V=ζ/(K+χ)≤ζ/2,

since K≥1. Thus ζ is relevant to the coefficient that multiplies the shared alpha coupling. A hypothetical bound ∫h′Q_X ds would yield from (4) nonnegative storage and ∫ζ ds bounds, including ∫a0 V on its active sector. But this alone does not presently control the product with signed T_α/Y, or any inverse excess near χ=b, or imply the independently sought cumulative I_b feedback. The actual pressure-viscosity F_⊥ tensor sum in Q_X is still open; do not treat (4) as a uniform upper bound for its integral.

All dissipative powers in (1) arose from a single split of the diagnostic variance gradient term. No fresh allocation of underlying reserved ¾D3 or J_E/A and no new positivity assumption on pressure. Neither signed alpha closure nor global regularity follows without a proved source and transfer estimate.

**GLOBAL REGULARITY — OPEN.**
