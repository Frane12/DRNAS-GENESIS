# Independent record-normalized centered variance absorption audit

27 Dec 2026. **DOKAZANO**: full common projected tensor pairing, exact split viscosity square in the diagnostic variance equation, dimensionless record weight and transformed uniform absorption of X. A sharper off-record factor is retained below. **OTVORENO**: control of the actual transformed tensor source, and its sufficient transfer to the original signed alpha/regularity target. No extra J_E/A or reserved ¾D3 is spent.

All equations on nonzero classical smooth R³ preterminal compact prefixes, ν>0. As in earlier independent centered stretching audit, U=||u||₂², Z=||ω||₂², A=||∇ω||₂², p=P/Z, Y=P−νA=Z′/2, c=Z/U, K=UA/Z²≥1, χ=UY/(ν Z²), q=Sω, v=q−pω, V=||v||². Use physical pressure π, H_p=∇²π; pressure is not the scalar p. Smoothness ensures ordinary integral identities on a preterminal prefix (no uniform bound of high norms at a hypothetical terminal time). All manipulations preserve the original fixed fluid history.

## 1. Common tensor, exact pressure-viscosity pairing and projections

The centered variance identity is

    V′+2pV+2ν||∇v||²
      =−2∫ v·H_pω−4ν∫ v·Σ_j(∂_j S)(∂_jω).

Define the full common tensor

    F=∇π⊗ω + 2ν Σ_j ∂_j u⊗∂_jω,

where (a⊗b)_il=a_i b_l and row divergence is (divF)_i=Σ_l ∂_l F_il. Because divω=0,

    div(∇π⊗ω)=H_pω,
    div Σ_j (∂_j u⊗∂_jω)=Σ_j (∂_j∇u)(∂_jω)
                         =Σ_j (∂_j S)(∂_jω).

The last equality uses the exact antisymmetric gradient: Ω=(∇u−∇uᵀ)/2 acts by cross product with ω up to sign and factor; differentiating gives (∂_jΩ)(∂_jω)=0. Thus the original full signed source is exactly 2⟨∇v,F⟩ in the variance equation, with no omission of the shared viscous commutator.

On smooth prefixes F∈L², e.g. ∇π∈L² and ω∈L∞ under sufficiently regular Sobolev solution; the pressure gradient follows from the actual projected momentum nonlinearity. Likewise ∂u∈L∞ and ∂ω∈L² there. No uniform higher norm estimate at T* is asserted.

Let Q_grad be the row-wise orthogonal L² Fourier projection onto gradient fields (multiplier kkᵀ/|k|² for each row); ∇v lies in its range. Here L=−Δ and set

    G=∇L^(−1)ω.

This tensor is an L² gradient field, since Plancherel, solenoidality and ω=curl u imply

    ||G||²=∫|ωhat(k)|²/|k|² dk=||u||²=U.
    ⟨∇v,G⟩=⟨v,ω⟩=P−pZ=0.

The second equality also follows by Fourier pairing, avoiding any assumption on a separate L² primitive L^(−1)ω at zero frequency. Define the actual jointly projected tensor

    F_⊥=Q_grad F−⟨Q_grad F,G⟩G/U.

Then ⟨∇v,F_⊥⟩=⟨∇v,F⟩, ||F_⊥||≤||Q_grad F||≤||F||. The tensor projection uses only ordinary L² orthogonality (not an L∞ Leray bound). In particular all pressure/viscosity terms enter the SAME projected norm; bounding parts independently first would lose possible actual cancellation. The exact variance law is

    V′+2pV+2ν||∇v||²=2⟨∇v,F_⊥⟩.                      (1)

## 2. Record weight, exact first-order law and split square

Use the log-energy clock s=log(U0/U), ds=2νc dt, so (log U)_s=−1, (log Z)_s=χ and p=νc(K+χ). Let B=UZ, B*=max_(0≤σ≤s)B(σ), R=B*/ν⁴, L_B=log(B*/B0), and

    d_B= U⁶ Z/(2ν² B*⁴),   X=d_B V.

The running maximum of locally AC B is locally AC and nondecreasing. All derivatives below a.e., no assumption on number of record episodes. Direct differentiation gives (log d_B)_s=−6+χ−4L_B,s. Dividing (1) by 2νc and multiplying d_B therefore gives exactly

    X_s+(6+K+4L_B,s)X+(d_B/c)||∇v||²
       =(d_B/(νc))⟨∇v,F_⊥⟩.                         (2)

The drift coefficient d=6+K+4L_B,s≥7, because K≥1 and L_B,s≥0. The enstrophy growth χ cancels from the coefficient, including times off records and with negative χ.

Split the diagnostic variance-gradient term into two equal parts, and complete the second half exactly:

    X_s+dX+(d_B/(2c))||∇v||²+S_ν=Q_source,
    S_ν=(d_B/(2c))||∇v−F_⊥/ν||²≥0,
    Q_source=(d_B/(2ν² c))||F_⊥||².                     (3)

The square and first half belong to the same original gradient term in (2), and are not charged elsewhere or counted twice. They do NOT supply a new independent J_E/A or ¾D3 reserve contribution.

## 3. Exact gradient lower estimate, including off-record improvement

Because Ωω=0 and divω=0,

    q=Sω=(ω·∇)u=div(u⊗ω).

Orthogonality v⊥ω gives ⟨v,q⟩=V=−⟨∇v,u⊗ω⟩. Thus

    V²≤||∇v||² ||u⊗ω||².

By Hölder and Sobolev with ||w||₆≤C_S||∇w||₂, and interpolation of ω from L² to L⁶,

    ||u⊗ω||²≤||u||₆² ||ω||₃²≤C_u Z^(3/2)A^(1/2),  C_u=C_S³.

Use any fixed valid universal constant ≥ this bound. This estimate uses no higher uniform norm for u and no energy floor. Consequently

    (d_B/(2c))||∇v||²≥ X²/[2c d_B C_u Z^(3/2)A^(1/2)].

Let κ=B/B*∈(0,1] be the true subrecord factor. The denominator is exactly

    2c d_B Z^(3/2)A^(1/2)
      =U⁵ Z^(7/2) A^(1/2)/(ν² B*⁴)
      = B^(9/2) sqrt K/(ν² B*⁴)
      = κ^(9/2) sqrt(K R).

Thus

    X_s+dX+ X²/(C_u κ^(9/2) sqrt(KR)) +S_ν ≤ Q_source.   (4)

Replacing κ≤1 produces the weaker proposed bound, with exact same budget. Off records the sharper denominator is smaller, and can matter if the history falls far below its previous product maximum. No lower bound on κ or upper bound on K required.

## 4. Dimensionless transform and independent AM-GM constant audit

Set h(X)=(1+X)^(1/3)−1 and H=R^(1/3) h(X). Since (log R)_s=L_B,s, h′=1/[3(1+X)^(2/3)], and

    3X h′−h=1−(1+X)^(−2/3)≥0,

the R derivative in H_s costs at most one L_B,s X h′ term. Equation (4) gives

    H_s + R^(1/3)h′[(6+K+3L_B,s)X
          +X²/(C_u κ^(9/2) sqrt(KR)) +S_ν]
      ≤ R^(1/3)h′ Q_source.                             (5)

For 0≤X≤1, the 6 term alone gives coefficient of X at least

    6 R^(1/3) h′≥2^(1/3) R0^(1/3),   R0=B0/ν⁴>0.

For X≥1, use genuine three-term AM-GM, splitting the second sum equally:

    K + X/(C_u κ^(9/2) sqrt(KR))
      ≥3 [K · (X/(2 C_u κ^(9/2) sqrt(KR)))²]^(1/3)
      =3 [X/(2 C_u κ^(9/2) sqrt R)]^(2/3).

After multiplying R^(1/3)h′ the coefficient of X is at least

    (2 C_u)^(−2/3) κ^(−3) [X/(1+X)]^(2/3)
      ≥ 2^(−4/3) C_u^(−2/3) κ^(−3).

Thus one may retain the stronger high-X off-record gain κ^(−3), or simply set

    c_* = min{2^(1/3)R0^(1/3), 2^(−4/3) C_u^(−2/3)} >0.

The previously proposed high-X constant 1/[3(2 C_u)^(2/3)] is conservative; the sharpened AM-GM constant above is valid. In all states along the prefix,

    H_s+c_* X+ R^(1/3) h′ S_ν ≤ R^(1/3)h′ Q_source.      (6)

The retained square remains nonnegative and explicit, with no need for a prior K bound. All discarded extra drift terms in (5) are nonnegative.

Dimension check with length ℓ and time τ: U has ℓ⁵τ⁻², Z ℓ³τ⁻², A ℓτ⁻², V ℓ³τ⁻⁴, ν ℓ²τ⁻¹, B and B* ℓ⁸τ⁻⁴, p τ⁻¹, c ℓ⁻². Then d_B has ℓ⁻³τ⁴, X,K,R,L_B,s,H are dimensionless, F has ℓτ⁻³, and both Q_source and S_ν are dimensionless. No positive lower bound on U or finite upper bound on the log-energy clock is assumed.

## 5. Scope and unresolved source

Integration of (6) on a true prefix gives

    H(s)+c_*∫₀ˢ X +∫₀ˢ R^(1/3)h′ S_ν
      ≤ H(0)+∫₀ˢ R^(1/3)h′ Q_source.

Boundedness of the RHS would control all named terms of this diagnostic account. But Q_source depends on the actual full joint pressure/viscosity tensor, and no uniform bound of its transformed cumulative integral is proved here. Nor does an estimate of this diagnostic variance alone automatically give the previously needed cumulative signed alpha bound or global regularity. Neither the pressure balance nor the record source remainder is replaced by a claimed closure. The original shared variance square has only been split once in (3).

**GLOBAL REGULARITY — OPEN.** Full J_E/A and ¾D3 unchanged.
