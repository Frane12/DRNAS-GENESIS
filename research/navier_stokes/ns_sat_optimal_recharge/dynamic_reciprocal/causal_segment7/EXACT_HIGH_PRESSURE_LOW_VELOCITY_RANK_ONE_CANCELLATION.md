# Signed high-pressure commutator: actual low undifferentiated velocity leg

DOKAZANO, additive to 62e918 and 8f37e4. Fixed smooth real solenoidal R³ history, ν>0, same actual pressure output filter p_h, p_l, K^5=C Z²/M_Z; U=||u||²₂, Z=||∇u||²₂, A=||Δu||²₂. Existing clocks ∫Zdt and ∫A/Z² dt finite and fixed-data positive Z floor on the hypothetical finite maximal history. No future higher bound, no new D_h allocation/J_E/A/¾D3.

Use 8f37e4's first-gradient decomposition for **actual remaining high donor** v=u−u_D (low donor separately paid only as in 62e918 §2, not with separately paid projected Reynolds legs). A_u=∇u with entries ∂_j u_i, A_v=∇v. Define M=A_v A_u+A_u A_v, g=tr(A_v A_u). Exact last term in C_h(v):
I=∫∇p_h·(M+g I_3)u.
Split only undifferentiated factor u=w+(u−w), w=P_Fu solenoidal low cutoff, support |k|≤CF. No derivative F′ because this is **source** splitting; K′ on existing E_h storage stays unchanged.

## 1. Exact rank-one Reynolds and divergence-free gain

For any two smooth solenoidal u,v,
div_first M has ℓ component
∂_i[(∂_jv_i)(∂_ℓu_j)+(∂_ju_i)(∂_ℓv_j)]
= (∂_j v_i)∂_{iℓ}u_j +(∂_ju_i)∂_{iℓ}v_j
= ∂_ℓ tr(A_v A_u).
Thus, as div w=0,
div[(M+gI_3)w]=2w·∇g+M_{iℓ}∂_i w_ℓ.

Since g=Lp−g_D, g_D=tr(A_D A_u), L=−Δ and actual pressure −Δp=tr A_u², exact sign:
I_w=−2∫p_h T_w Lp + 2∫ p_h T_w g_D −∫p_h M_{iℓ}∂_i w_ℓ
=2∫∇p_h·S_w∇p_h−2∫p_h T_w Lp_l−2∫∇p_h·w g_D−∫p_h M_{iℓ}∂_i w_ℓ.
Signs use skew transport and identity ∫p_h T_w Lp_h=−∫∇p_h·S_w∇p_h. If v=u (alternative no low donor split), g_D=0 and M=2A_u². This gives physically meaningful cancellation of constant undifferentiated velocity in the full v=u first-gradient term: only ∇w terms and low-pressure overlap remain. No Galilean assumption on finite-energy field, actual smooth Fourier low filter.

## 2. Existing-clock estimates, no pressure square debit

Smooth bounded fixed radial filter family has uniform L^p operator norms, derivative Bernstein and Fourier constants. ∥∇w∥∞≤C F^(5/2)√U, ∥w∥∞≤C F^(3/2)√U, and ∥A_D∥∞≤C D^(5/2)√U. Uniform ∥p_h∥₃≤C∥u∥₆²≤CZ by pressure Riesz multipliers. Actual ∥∇p_h∥₂≤C∥u·∇u∥₂≤CZ^(3/4) A^(1/4) by Sobolev and incompressibility. ∥M∥₃/₂≤C√(ZA) by interpolation ∥A_v∥₃, ∥A_u∥₃≤CZ^(1/4)A^(1/4).

The first and fourth terms of I_w are each bounded in absolute value by C F^(5/2)√U Z^(3/2)A^(1/2).
The second is exactly same type as previous low-pressure overlap, any w norm₂≤C√U:
|∫p_h T_w Lp_l|≤C K^6 U^(7/4) Z^(3/4).
The third is bounded by
C F^(3/2)D^(5/2) U Z^(5/4)A^(1/4)
using ∇p_h in L², w and A_D in L∞, A_u in L².

Original PS coefficient ξ/(4ν³c²Z) per ds=2νc dt, hence physical ξ U/(2ν²Z²)dt; harmonic w_clock≤1 (not velocity w). Therefore the first and fourth terms pay
Cν∫F^(5/2)U^(3/2) (A/Z²)^(1/2) Z^(1/2)dt,
finite for F^5 U³≤C.
Third pays
Cν∫F^(3/2)D^(5/2)U² Z^(−1/4)(A/Z²)^(1/4)dt,
finite provided F^(3/2)D^(5/2)U²≤C Z. Second finite from K≤CZ^(1/5), U≤U0, fixed-data positive Z floor. These estimates use no D_h or J_E/A debit. Choose for example D=F=min(d_0 U^(−3/5), d_1 Z^(1/4)U^(−1/2)) with dimensioned fixed constants. Then prior low-donor gate and both new low-velocity gates hold, without lower U assumption; D,F can vanish/be small depending on data. Or for v=u alternative require only F^5U³≤C.

This is stronger than direct estimation of original I_w by ∥w∥∞∥H_h∥₂∥A_u∥₂∥A_v∥₃, which would require F^3 U³ Z²≤C if no pressure square spent. The actual divergence-free geometry exchanges the troublesome undifferentiated velocity for ∇w plus already-controlled low overlap and a genuinely low-donor trace correction.

## 3. Ownership and residual

After low donor and prior mixed low pressure overlap paid, the actual C_h(v) consists of high pressure strain ∫∇p_h·S_v∇p_h plus I_w+I_{u−w}. Pay I_w **once**, including its own −2∫p_h T_w Lp_l. This is a separate occurrence in the exact expression, not claiming another credit from the previous −∫p_h T_v Lp_l. Keep remaining high strain and I_{u−w} jointly signed; no double paying projected Reynolds legs. Full high geometry/transport remaining pressure square may be used **only with the actual reduced source**, not simultaneously with original full transport square. No sign asserted for I_{u−w} or total C.

The remaining first-gradient source has high transport donor v AND high undifferentiated u−w; gradients A_u,A_v still full. No inference that all high frequency terms now close. Tensor G_eff, ξ activation, spatial source Qsp etc retain exact original PS coefficients. No global proof. This actual source-only sector uses full nonlinear pressure and Reynolds rank-one structure before absolute estimates, including energy decay U→0. No repeated energy-clock credit as a dissipative term; each known finite clock used as an upper-bound integrability certificate only.

GLOBAL REGULARITY — OPEN.
