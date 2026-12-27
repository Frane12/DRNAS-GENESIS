# GENESIS — exact H^-1 relative commutator audit and independent causal variance channel

27 Dec 2026. **DOKAZANO** precise square/Pareto allocations, actual relative H^-1 commutator bound and cancellation audit, independent relative H^-1 variance evolution with shared projected pressure, signed frequency-ratio transfer and full-clock normalization plus explicit high-K residual controls. **OTVORENO** actual common projected tensor forcing and full α feedback. No extra J_E/A, ¾D3 or double-counted viscosity. All regularity assumptions are smooth nontrivial preterminal R³ prefixes only.

Notation from EXACT_JOINT_TENSOR_ALPHA_SHIFTED_SQUARE_AND_SCALAR_ABSORPTION.md and previous shared tensor notes. To avoid confusing pressure, p=P/Z denotes spatially constant stretching mean; H_p actual pressure Hessian. U=||u||²,Z=||ω||²,A=||Lu||², Y=Z'/2=P−νA, K=UA/Z²≥1 instantaneous, B_c=UZ, r=B_c/ν⁴, c=Z/U, χ=UY/(νZ²), π=p/(νc)=χ+K. Clock s=log(U0/U), d0=U²/(2ν²Z³), d_H=cd0=U/(2ν² Z²), ζ=d0 V, q=Sω, v=q−pω, V=||v||², ⟨v,ω⟩=0. z=L^-1ω, G=∇z, F=∇p_NS⊗ω+2νΣ∂u⊗∂ω, F_perp=QF−⟨F,G⟩G/U. Moving b=1+f≥1, ξ=(1−b/χ) on χ>b and 0 otherwise. C=⟨z,q⟩, C_v=⟨z,v⟩=C−pU, δ=C_v/(νZ), C̃=C/(νZ)=χ+K+δ. Use physical-time primes (unless subscript s).

## 1. Exact square allocations, full Pareto frontier, and non-double-counting

In previous alternate scalar projection decomposition (M), before fully using relative commutator,

    ξ(C̃−K)_s − ξ[(C̃−χ)²/2+χ(χ−1)+2χK+K²/2]
                 −ξd_H(V_-1+J_c),

where V_-1=||L^-1/2q−(C/U)L^-1/2ω||² and J_c=⟨[u·∇,L^-1]ω,q⟩. The exact shifted-square expense at most ξK²/8 was previously paid once. Consequently the remaining displayed K/δ quadratic, in this alternate expression, reads

    B(K,δ)=7K²/8+Kδ+δ²/2
          =3K²/8+(δ+K)²/2
          =3δ²/14+(7/8)(K+4δ/7)².

Both displayed allocations are exact but alternatives, not additive. For desired nonnegative simultaneous payments a K²+d δ² for every K≥1 and real δ, the exact necessary and sufficient condition is

    7/8−a≥0, 1/2−d≥0, (7/8−a)(1/2−d)≥1/4,

because the residual quadratic form must be positive semidefinite (K≥1 still allows every ratio δ/K). The determinant boundary is the full Pareto frontier a∈[0,3/8], d=1/2−1/[4(7/8−a)], including (a,d)=(0,3/14),(3/8,0),(1/8,1/6),(1/4,1/10). With β_d=1/2−d>0, the explicit residual square β_d(δ+K/(2β_d))² plus (7/8−a−1/(4β_d))K² verifies sufficiency and the minimizing ratio verifies necessity. No endpoint with β_d=0 qualifies.

This accounting is exact only in the displayed **alternate** scalar form. If one later substitutes the fully coupled relative equation below, those negative quadratic terms and 2χK are used in cancellation and cannot also be asserted as independently saved. The direct JOINT estimate retains the scalar representation −ξ(3χ²+3K²/4)/2+ξ d_H⟨F,G⟩−νξd0A' after shift payment.

## 2. Actual C_v evolution and exact relative commutator

Let V_v=||L^-1/2 v||² and J_v=⟨[u·∇,L^-1]ω,v⟩. The pairings are finite on smooth prefixes: q=div(u⊗ω), u⊗ω∈L², and L^-1/2 q∈L² by Fourier multiplier ik/|k|; L^-1/2ω has norm sqrt U. Thus G_v=∇L^-1v∈L², even if L^-1v itself is not L². Homogeneous Sobolev and cutoff limits justify the pairings with v, ω and tensors; derive first on smooth decaying cutoffs and pass by integrability. From

    D_t z=L^-1q−νω+[u·∇,L^-1]ω,
    D_t v+p v−νΔv=−div F−(p²+p')ω,

differentiate C_v with incompressible transport. The mean terms pC_v cancel and all ⟨v,ω⟩ and ⟨z,Δv⟩ vanish. This gives EXACTLY

    C_v'=V_v+J_v+⟨G,F⟩−U(p²+p').

Divide by νZ and change clocks:

    δ_s+χδ = d_H(V_v+J_v+⟨G,F⟩) −π²/2−π_s−π(χ+1).   (CV)

This identity follows with no upper bound for δ or K. The actual commutator has a first-gradient contraction: [L,u·∇]z=−Δu_k ∂_k z−2∂_j u_k ∂_{jk}z; after integration by parts in j,k and div u=0,

    J_v=2∫Σ S_jk G_ij (G_v)_ik = 2⟨G S,G_v⟩.

Same for q instead of v. Write β=C_v/U=νcδ, G_q=G_v+pG; ∫S:GᵀG=−C by integration by parts, Δz=−ω and C=⟨z,u·∇ω⟩ (kinetic energy stretching/transport equality). Hence

    J_c=J_v−2pC.

The H^-1 norm of q splits ||L^-1/2q||²=V_v+2p C_v+p²U; using the exact mean identity from the previous audit yields

    ⟨G,F⟩=C'+p²U−V_v+2νP−J_v.

Substitute (CV) into the scalar terms AFTER the previous shift payment:

    ξ d_H⟨F,G⟩ −νξ d0 A' −ξ(3χ²/2+3K²/8)
       = I_b,s + ξ[δ_s+χδ−d_H(V_v+J_v)+K²/8].

We used −νd0A'=−K_s−K(1+2χ), π_s−K_s=χ_s, and I_b,s=ξ(χ_s+χ). The exact polynomial cancellation restores I_b itself! In particular the original favorable expanded 2ξχK, Pareto squares, etc. cannot simultaneously be counted as additional saved damping when this whole relative expression is also used. The residual +K²/8 is precisely the already incurred shifted-square payment, not a new gift. Keep E shift ownership consistent.

Likewise ξδ_s=[ξδ]_s−δ ξ_s with ξ_s=1_{χ>b}[b(α−2)−(b+b_s)/χ] a.e.; no division by R=(χ−b)_+ needed. The derivative term −δ ξ_s returns an actual variable signed α contribution and moving boundary; cannot claim uniform strict coefficient by dividing by R near threshold. Activation weights vanish in endpoint but δ can be large/time-varying.

## 3. Actual relative commutator bound and sharper H^-1 projection

Hölder, Sobolev and interpolation yield ||S||₃≤C Z^(1/4)A^(1/4), ||G||₆≤C√Z, hence

    |J_v|≤C Z^(3/4) A^(1/4) sqrt(V_v),
    |d_H J_v|≤C (K r)^(1/4) sqrt(d_H V_v).

For any fixed ε>0, Young gives −d_H(V_v+J_v)≤−(1−ε)d_H V_v+C_ε sqrt(Kr). This pays the indicated fraction of actual H^-1 term but leaves a real K/r-dependent cost. In the fully substituted scalar law above there is no simultaneously saved K² damping available for this cost; using it again from the alternate form is double counting. No uniform r or K condition assumed.

The exact orthogonal relative vector H=G_v−βG satisfies H⊥G, ||H||²=V_v−C_v²/U=:V_H≥0. Since ⟨∇v,G⟩=0 and ⟨∇v,G_v⟩=V, H≠0 iff V>0; ∇H∈L² and ||∇H||²=V+β²Z. Writing projected GS as

    W_Q=Q(GS)+(C/U)G,   Q row-wise gradient projection,
    J_v=2⟨W_Q,H⟩−2β C,

gives exact

    V_v+J_v = ||H+W_Q||²−||W_Q||² + (C_v²−2C_v C)/U.

This is a sharper relative commutator square preserving the joint sign and mean term. Its normalized leftover ||W_Q||² d_H≤C sqrt(Kr) by same Sobolev bounds; the mean term is not automatically favorable (indeed normalized d_H(C_v²−2C_v C)/U=δ²/2−δ C̃). The orthogonal square belongs to this exact alternate commutator expression, not a new viscosity debit.

## 4. Independent full dynamic relative H^-1 variance and frequency transfer

There is a genuinely new dynamic storage identity beyond the scalar C_v audit. Pair D_t v with w=L^-1 v. Transport gives

    −⟨w,u·∇v⟩=⟨u·∇w,v⟩
                =∫Σ S_jk (G_v)_ij (G_v)_ik
                =⟨G_v S,G_v⟩

by integration by parts, since v=Lw, div u=0. Thus

    V_v'/2+p V_v+νV
       = ⟨G_v,F⟩−(p²+p')C_v + ⟨G_v S,G_v⟩.

Subtract derivative C_v²/(2U) using C_v' equation and U'=-2νZ. With G_v=H+βG, ⟨G,F⟩ coefficients and (p²+p')C_v cancel. Also

    ⟨G_v S,G_v⟩−β J_v = ⟨HS,H⟩+β² C,
    pV_v+β V_v+νc β²U−β² C
       = (p+β)V_H+ν c β²U

since C=U(p+β). Therefore the independent exact relative variance law is

    (1/2)V_H' + (p+β)V_H + νV + ν c β² U
         = ⟨H,F_perp⟩ + ⟨HS,H⟩.                      (HVAR)

Here νV+νcβ²U=ν||∇H||² because ||∇H||²=V+β² Z. This is the one true diagnostic gradient of this orthogonal storage, not a new independent physical dissipation credit; if combining with other auxiliary identities, track coefficients and no double-count. No guarantee p+β=ν c C̃ has favorable sign. Tensor strain ⟨HS,H⟩ is actual full field, not pressure replaced by a scalar model.

The signed directional γ=⟨F_perp,H⟩/V_H for V>0 is shared with the L² variance law. Put F_r=F_perp−γH, D_r=∇v−(V/V_H)H. Orthogonality gives ||D_r||²=||∇v||²−V²/V_H and ⟨∇v,F_r⟩=⟨D_r,F_r⟩. Subtract logarithmic derivatives of the two exact balances; γ cancels identically. For actual m_v=V/V_H (only V>0),

    (log m_v)' + (2ν/V)||D_r−F_r/(2ν)||²
       =2β + (2ν c β² U)/V_H − 2⟨HS,H⟩/V_H
             + ||F_r||²/(2ν V).

This is a true joint frequency-transfer law, not new independent damping. V=0 implies H=0; ratio not defined there, no division or continuation by invented values. No universal sign or finite cumulative ratio bound shown, and it cannot be integrated across zero without an explicit valid extension/ownership.

## 5. All-history normalized relative variance and actual high-K paid sector

Define η=d_H V_H≥0 and D_H=d0||∇H||²=ζ+δ²/2. Normalizing HVAR in the original energy time, since dlog d_H/ds=−1−2χ,

    η_s+(1+3χ+K+δ) η + ζ+δ²/2
         = (d0/ν)[⟨H,F_perp⟩+⟨HS,H⟩].

On active masks this contains actual ζ and δ², but the coefficient can be adverse. Direct actual-product weight Θ=r³η eliminates χ globally (r_s/r=χ−1), giving exact

    Θ_s+(4+K+δ) Θ + r³(ζ+δ²/2)
          = r³ (d0/ν)[⟨H,F_perp⟩+⟨HS,H⟩].            (HN)

No record mask, no resets, no assumption χ or δ sign. The normalized storage is bounded by the actual material tensor bound

    η=d_H||H||²≤d_H||L^-1/2 q||²
      ≤d_H||u⊗ω||²≤ C_H sqrt(Kr)

with universal C_H=C_T/2 from previous material coercivity estimate. The key inequality uses gradient projection of q and removal of G from G_q=∇L^-1q; H is that residual (p and β total). No upper bound imposed on r,K. In particular

    (4+K+δ)η+δ²/2 = (δ+η)²/2+(4+K)η−η²/2

is favorable on η≤2(4+K) for any δ. This gives a true low-relative-variance state selector, not all-history coverage.

A concrete global residual inequality follows from Sobolev and Young with actual signed terms retained until now. Use ||S||₃≤C Z^(1/4)A^(1/4), ||H||₃²≤C sqrt(V_H) sqrt(||∇H||²) to obtain

    |(d0/ν)⟨HS,H⟩| ≤ C_s (Kr)^(1/4) sqrt(η D_H)
                         ≤ D_H/4 + C_s² sqrt(Kr) η.

Let Qζ=d0||F_perp||²/(2ν²c) (one common projected tensor source) so

    |(d0/ν)⟨H,F_perp⟩| ≤ sqrt(2η Qζ)
                          ≤ (4+K)η/8 + 4Qζ/(4+K).

Also δ η≥−δ²/8−2η². Inserting in HN and partitioning the remaining (4+K)η gives the all-history inequality, with no mask transitions:

    Θ_s + r³[3ζ/4 + δ²/4 + (4+K)η/8]
      ≤ r³[ 4Qζ/(4+K)
             + η(2η−(4+K)/2)_+
             + η(C_s² sqrt(Kr)−(4+K)/4)_+ ].          (HC)

Both displayed residuals vanish on actual high-K states satisfying K≥max{(4 C_H)² r,(4 C_s²)² r,1}. This is a genuine restricted scalar/strain payment sector from the original identities, not a bound for the projected tensor forcing. No assumption of reaching it or bounding duration of its complement. On hypothetical finite singular trajectory r≥r_min>0 by previous invariant product basin; thus an actual uniform cumulative right-hand bound in (HC) would control both full-history ∫ζ ds and ∫δ² ds. No such general right-hand bound yet proved, and this is an alternative auxiliary relative storage, to be combined with other exact identities only with explicit matching ownership. On the other hand, curvature/frequency relation may be tested numerically as an independent diagnostic of coupled H^-1 response rather than a new unconstrained scalar model.

**Precise remaining barrier:** actual common projected F_perp forcing and low-K/large-relative-variance/strain residuals in HC, as well as total signed original α feedback (no separately counted expanded scalar negatives). This independent H^-1 dynamic channel is not a proof of universal absorption. **GLOBAL REGULARITY — OPEN.**
