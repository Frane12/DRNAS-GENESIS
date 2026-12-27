# GENESIS — common pressure/mixed tensor, projected diagnostic square and material variance coercivity

27 Dec 2026. **DOKAZANO** exact divergence cancellation of the pressure and mixed viscous forcing of directional stretching variance, shared tensor square with genuine orthogonal projection (including signed directional coefficient), quadratic variance damping from actual velocity-vorticity stress, and exact material-storage compatibility audit. **OTVORENO** actual uniform signed forcing of the joint tensor or global α feedback. No extra J_E/A, reserved ¾D3 or double-counted viscosity. All notation from EXACT_ALPHA_VARIANCE_CAUSAL_STORAGE_AND_SHARED_PRESSURE.md and EXACT_ALPHA_VARIANCE_PRODUCT_RECORD_NORMALIZATION.md. U=||u||², Z=||ω||², A=||Lu||², B3=||∇Lu||², K=UA/Z², B_c=UZ; q=Sω, p_e=P/Z, v=q−p_eω, V=||v||²; L=−Δ and p_NS actual pressure. All integrals are spatial L² pairings on classical sufficiently regular pre-terminal R³ prefixes (not assumed at a terminal time).

## 1. Exact common tensor divergence

The physical signed variance evolution already proved is

    V'+2p_e V+2ν||∇v||²=−2⟨v,H_pω⟩−4ν⟨v,J⟩,
    J=Σ_j(∂_j S)(∂_jω),   H_p=∇²p_NS.

For any smooth vector field w with a=curl w, the antisymmetric part of ∇w annihilates a. Thus S(w) a=(a·∇)w, equivalently (∇w)^T a=(a·∇)w. Apply to w=∂_j u, a=∂_jω, then div a=0, to obtain

    (∂_j S)(∂_jω)=(∂_jω·∇)∂_j u
                 =div(∂_j u⊗∂_jω).

Our divergence is in the second tensor index. Likewise div ω=0 gives H_pω=div(∇p_NS⊗ω). Define the **same actual** tensors

    F_p=∇p_NS⊗ω,
    F_J=Σ_j ∂_j u⊗∂_jω,
    F=F_p+2ν F_J.

Therefore the whole pressure/mixed contribution becomes one contraction, before taking any absolute values:

    V'+2p_e V+2ν||∇v||² = 2⟨∇v,F⟩.                     (A)

In particular no separate mixed derivative needs to be estimated after this equality. The tensor F is neither an externally assigned force nor positive in general. Its two components may cancel and must remain in the common pairing.

## 2. Exact orthogonal projections before completing any square

Apply the row-wise gradient projection Q, defined by its Fourier multiplier k⊗k/|k|² on the second tensor index for nonzero k. This is the L²-orthogonal projection onto gradient rows, no L∞ Leray bound. Since ∇v is gradient row-wise,

    ⟨∇v,F⟩=⟨∇v,QF⟩,
    ||QF||²=||L^(−1/2) div F||²≤||F||².

There is an additional exact global orthogonality. Put G=∇L^(−1)ω; by Plancherel, solenoidality and ω=curl u,

    ||G||²=||L^(−1/2)ω||²=U,
    ⟨∇v,G⟩=⟨v,ω⟩=0.

For nontrivial U>0, define

    F_perp=QF−(⟨F,G⟩/U)G.

Hence ⟨∇v,F⟩=⟨∇v,F_perp⟩ exactly and

    ||F_perp||²=||QF||²−⟨F,G⟩²/U≥0.

The projected tensor cost is no larger than the unprojected one. This is a genuine sharpened source, not a second budget. It removes the longitudinal mean direction of the actual combined pressure/mixed action; no assumption of generic alignment. Degenerate U=0 means zero flow, handled separately.

For any fixed 0<σ≤1, complete the single diagnostic square in (A):

    V'+2p_eV+2ν(1−σ)||∇v||²
      +2νσ||∇v−F_perp/(2νσ)||² = ||F_perp||²/(2νσ).       (SQ)

The entire original 2ν||∇v||² is partitioned once. With σ=1 it is all inside the square; with σ<1 the displayed leftover is only the corresponding fraction. Neither may be counted again as J_E/A or a reserved ¾D3 debit. Dropping nonnegative square bounds the variance source but does not estimate its positive RHS.

Optional actual signed directional diagnostic: A_tensor=u⊗ω∈L² on smooth Sobolev prefixes and q=div A_tensor (divω=0), so L^(−1/2)q∈L² via the Fourier multiplier ik/|k|. Hence G_v=∇L^(−1)v∈L², since v=q−p_eω. Define

    H=G_v−(⟨G_v,G⟩/U)G,
    H⊥G,  ⟨∇v,H⟩=V.

If V>0 then H≠0 by the last equality. Set γ=⟨F_perp,H⟩/||H||² and F_r=F_perp−γH. We then have

    V'+2(p_e−γ)V+2ν(1−σ)||∇v||²
         +2νσ||∇v−F_r/(2νσ)||² = ||F_r||²/(2νσ).

This separates actual signed γV transfer to the variance direction from the residual tensor. If V=0 set γV=0 and F_r=F_perp, without dividing by H. The zero-gradient identity is then consistent. Neither γ nor p_e−γ is assumed to have a universal sign or boundedness near degeneracy. This is a diagnostic of actual physical alignment, not an asserted damping gain: adverse γ remains in the exact account.

## 3. Material tensor identity and direct-storage tautology audit

Set A_tensor=u⊗ω. From full material NS and vorticity equations,

    (D_t−νΔ) A_tensor = −∇p_NS⊗ω +u⊗q−2νΣ_j∂_j u⊗∂_jω
                       =u⊗q−F. 
    q=div A_tensor.

The tensor F therefore contains a single exact coupled material mismatch with all pressure and mixed diffusion included. One must not independently choose its two parts. It is tempting to claim the mixed tensor is paid by a signed material endpoint. Test this directly.

Because ⟨∇v,A_tensor⟩=−⟨v,q⟩=−V, material integration by parts gives

    ⟨∇v,F⟩ = ⟨∇v,u⊗q⟩ + V' + ⟨D_t∇v,A_tensor⟩
                +ν⟨∇v,ΔA_tensor⟩.

Use D_t∂_j v_i=∂_j D_t v_i−(∂_j u_k)∂_k v_i. Its commutator contraction is exactly −⟨∇v,u⊗q⟩, since ω_j∂_j u=q. The derivative piece is −⟨D_t v,q⟩. Thus

    ⟨∇v,F⟩ = V'−⟨D_t v,q⟩ +ν⟨∇v,ΔA_tensor⟩.

Differentiate ⟨v,ω⟩=0 with incompressible transport: ⟨D_t v,ω⟩=−⟨v,D_tω⟩=−V−ν⟨v,Δω⟩. Hence ⟨D_t v,q⟩=V'/2−p_e V−ν p_e⟨v,Δω⟩, whereas ν⟨∇v,ΔA_tensor⟩=−ν⟨v,Δq⟩=ν||∇v||²−ν p_e⟨v,Δω⟩. These last mixed terms cancel, leaving

    ⟨∇v,F⟩=V'/2+p_e V+ν||∇v||²,

exactly (A) again. The direct cross-storage endpoint is the same variance balance, not an independent closure. This calculation explicitly rules out treating its derivative as an additional independent budget.

The tensor norm storage itself obeys

    (||A_tensor||²)'/2+ν||∇A_tensor||²
        =⟨A_tensor,u⊗q−F⟩.

This is a different contraction of the same F, with no proved sign or bound implying control of ⟨∇v,F⟩. The material identity by itself justifies neither new dissipation credits nor an upper bound on the joint source.

## 4. Genuine coercive consequence of the actual material tensor

Even though its direct cross-storage gives the same variance law, the tensor gives a useful new algebraic gradient lower bound:

    V²=|⟨∇v,A_tensor⟩|² ≤ ||∇v||² ||A_tensor||²,
    ||A_tensor||²≤||u||₆² ||ω||₃²≤C_T Z^(3/2) A^(1/2),

where C_T can be taken from the homogeneous Sobolev constant and L²/L⁶ interpolation (e.g. C_S³). Thus

    ||∇v||² ≥ V²/(C_T Z^(3/2) A^(1/2)).

This bound holds on nonzero smooth prefixes, including V=0 by zero lower side. No higher Sobolev budget introduced. It is an estimate on the **existing** diagnostic gradient, not another dissipative term.

In energy clock s=log(U0/U), d0=U²/(2ν²Z³), ζ=d0 V, the diagnostic gradient term obeys

    (d0/c)||∇v||² ≥ [2ν²/(C_T sqrt(K B_c))] ζ².

For direct product record normalization, B_*=max UZ, d_B=d0(B_c/B_*)⁴, Xi_B=d_B V, L_B=log(B_*/B_c(0)), λ=(L_B)_s≥0. The coefficient is stronger off records:

    (d_B/c)||∇v||² ≥ [2ν²/(C_T sqrt(K B_c))] (B_*/B_c)⁴ Xi_B².

Indeed c d0||A_tensor||²≤ C_T sqrt(KB_c)/(2ν²). Now insert the exact square SQ (without optional γ decomposition) into the previously derived globally coercive record equation:

    Xi_B,s+(6+K+4λ)Xi_B +(1−σ)(d_B/c)||∇v||²
      +σ(d_B/c)||∇v−F_perp/(2νσ)||²
       = d_B/(4ν²σ c)||F_perp||².                           (RB-SQ)

For σ<1 apply the lower bound to the displayed fraction 1−σ only. This gives genuine quadratic variance damping with globally favorable linear coefficient ≥7 and a single joint projected tensor cost. No off-mask negative normalization and no reset; equality Xi_B=ζ holds on actual positive product records. If using the optional γ projection the linear coefficient instead becomes 6+K+4λ−γ/(νc), signed and not assumed favorable; the residual square uses F_r. The quadratic gradient fraction remains the same. Neither variant constitutes a proof of bounded Xi_B or product without control of its actual forcing; coefficient 2ν²/(C_T sqrt(KB_c)) can degenerate if KB_c grows without bound.

## 5. What coarse estimates do and do not pay

For diagnostic scale, bounded pressure gradient projection on L³ gives ||∇p_NS||₃≤C||u·∇u||₃≤C||u||₆||∇u||₆, hence ||ω⊗∇p_NS||²≤C Z A². Mixed F_J satisfies ||F_J||²≤||∇u||₄² ||∇ω||₄²≤C Z^(1/4) A B3^(3/4), using L²/L⁶ interpolation and Sobolev on corresponding derivatives. All constants standard finite homogeneous Sobolev and L³ projection constants, no L∞ projection. These are crude **separate** estimates only, not the chosen exact cost; the actual norm retains the cross term and both orthogonal reductions.

With K3=U² B3/Z³, using these separate estimates in the normalized source of RB-SQ gives respectively scales

    pressure:    C/(σ ν⁴) K² B_c (B_c/B_*)⁴,
    mixed:       C/(σ ν²) K K3^(3/4) sqrt(B_c) (B_c/B_*)⁴.

The original finite energy ∫Zdt does not alone give a uniform bound of those energy-clock integrals without extra information on K, B_c, K3 and their actual correlations. On true product records the geometric ratio is one. On deep off-record portions it can reduce the cost but no proof of full temporal control is supplied. In particular do not assume higher moments bounded, use J_E/A again or subtract the saved ¾D3. The actual useful selector, should one prove bounds, is for the single common projected tensor or signed γ/F_r pair, not independently chosen pressure and mixed magnitudes. Any pointwise comparison of that cost to existing damping proves only its specified regime, not all trajectories.

**Precise remaining barrier:** prove a uniform cumulative estimate for the actual joint signed/projected tensor source on the physical complement, including phases, material history and the actual role of the directional γ transfer; or another genuinely independent full-NS feedback bound. The shared square and new quadratic gradient coercivity are exact but do not alone bound the forcing. Record-only normalization also cannot silently supply an unweighted all-mask I_b estimate. **GLOBAL REGULARITY — OPEN.**
