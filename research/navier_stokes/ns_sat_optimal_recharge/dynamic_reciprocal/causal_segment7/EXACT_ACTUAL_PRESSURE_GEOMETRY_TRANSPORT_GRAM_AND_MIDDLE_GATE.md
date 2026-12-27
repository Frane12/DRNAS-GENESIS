# Actual pressure/geometry/transport Gram evolution and middle-output signed gate

DOKAZANO exact identities on smooth R³ finite prefixes, ν>0. Same actual PS ledger of 34d7997, 62e918, 8f37e4, d992ad4; original U,Z,A, energy clocks as independently audited 457cfdd6. No new dissipative storage, no extra D_h/J_E/A/¾D3. Gram is a diagnostic of actual existing signed quadratic source, not a new function postulated bounded. One fixed history.

## 1. Complete physical tensor evolution

Write T=u·∇, Lν=∂t+T−νΔ, A_u=∇u, H=∇²p, ω=curl u, R=u⊗u. Formula Lν(fg)=f Lνg+g Lνf−2ν∑∂if∂ig, componentwise. Exact
 Lνu=−∇p, Lν A_u=−A_u²−H=:F_A, Lνω=A_uω=:F_ω,
 LνR=−∇p⊗u−u⊗∇p−2ν∑∂iu⊗∂iu=:F_R.
Pressure H=M R, M(k)=k_a k_b k_i k_j/|k|² off zero, ∇²p from full Reynolds pressure, not truncated state. For each actual smooth pressure output selector χ_j(k,t) (full, high, middle, etc.), M_j=χ_j M, H_j=M_jR:
 LνH_j=M_jF_R+[T,M_j]R+dot M_j R.
Here dot M_j includes every moving cutoff derivative (if χ_j is product of masks differentiate all factors). [T,M_j] has exact Fourier kernel i(2π)^(-3/2)[û(p)·(k−p)] [M_j(k−p)−M_j(k)] Rhat(k−p). Leray dependence retained in pressure; these are actual quantities, no Galerkin truncation.

Actual G_eff=−A_u A_u^T−a ω⊗ω, a=1+(1+κY)θ, θ=(b−B_entropy)/Be, Be=B_entropy−C0, ρ=|ω|²/Z, b=log(1+ρ/ε). C0 as original entropy correction, all global moments from actual history. Define Z′ physical, κ′,Y′ global with original exact PS laws (s-derivative times 2νc). Then
 Lνρ=2ω·F_ω/Z−2ν|∇ω|²/Z−(Z′/Z)ρ,
 Lν b=(Lνρ)/(ρ+ε)+ν|∇ρ|²/(ρ+ε)²,
 Lνθ=((Lνb)−B_entropy′)/Be−(Be′/Be)θ,
 Lνa=(1+κY)Lνθ+(κ′Y+κY′)θ.
No treating entropy weight as frozen. Exact
 LνG_eff=−F_A A_u^T−A_u F_A^T+2ν∑∂i A_u ∂i A_u^T
 −a(F_ω⊗ω+ω⊗F_ω)−(Lνa)ω⊗ω
 +2ν a∑∂iω⊗∂iω+2ν∑∂ia ∂i(ω⊗ω).
This is signed full geometric source; products of gradients and entropy are not independent nonnegative dissipations.

For actual high donor v=P_Hu (the full donor also allowed), T_v=v·∇, v equation includes moving donor cutoff
 Lνv=−P_H∇p+[T,P_H]u+dot P_H u=:F_v.
If donor is an instantaneous source mask from 62e918, no derivative is needed in PS itself, but derivative must be included in this new *diagnostic evolution*. For V=−T_vR/(2ν) exact
 LνV=−[T_vF_R+(F_v−T_vu)·∇R−2ν∑(∂iv)·∇∂iR]/(2ν).
If using projected high-high version V_HH=−(1−P_B)(T_v R_H)/(2ν), R_H=(1−P_B)R, then LνR_H=(1−P_B)F_R+[T,1−P_B]R+∂t(1−P_B)R; similarly outer filter yields both commutator and time derivative. Do not mix this with full-donor V after separately paying low Reynolds legs. Every [T,F] is physical Fourier convolution with symbol difference, not evaluation on low band alone.

Let Q be original rank-one Hessian orthogonal projection (order zero, no k=0 issue on R³). Then
 Lν(QG_eff)=Q LνG_eff+[T,Q]G_eff,
 Lν(QV)=Q LνV+[T,Q]V.
If an additional moving output selector is inserted in these diagnostics, differentiate it as above; do not infer projected material derivatives commute.

## 2. Joint Gram law: one actual indefinite PS contraction, no new dissipative budget

Actual vector F=(H,H_h,H_m,QG_eff,QV) (any other genuine split retained as additional entries); let n=U/Z², c=Z/U, ds/dt=2νc, χ=(P/Z−ν A/Z)/(νc). Full Gram M_ij=n⟨F_i,F_j⟩ (real L²). Existing normalization n_s=−(1+2χ)n. Exact
 (M_ij)_s=n/(2νc)[⟨LνF_i,F_j⟩+⟨F_i,LνF_j⟩−2ν∑⟨∂ℓF_i,∂ℓF_j⟩]−(1+2χ)M_ij.
Transport cancels globally by div u=0 (all decaying/integrable smooth-prefix terms; justify cutoff limits or density). If using active harmonic wξ, keep (wξ)_s M_ij plus wξ times above. All cross terms present. For any **constant** vector β, β^TMβ≥0 and its diffusion part is −n/c ∑||∂ℓ(β·F)||²; for variable β extra derivatives β_s. This is diagnostic quadratic geometry, not an available extra square in original PS.

D_h=⟨H,H_h⟩, since original one χ_h weight, not squared. Actual signed pressure source
 nN_h=−M_{H,H_h}/2+M_{H_h,QG_eff}+M_{H_h,QV}.
This is an indefinite linear contraction even though Gram PSD. Its s-derivative is precisely the same signed combination of complete law above; no positivity of off-diagonal diffusion implied. Completing the square in original source retains existing edge D_h−||H_h||² and negative and positive norms with their actual coefficients. No new stock added to J, and no new pressure dissipation credit inferred from differentiated Gram. If weights move there are full returns. This exact law displays coupling of phase/amplitude/transport and gradient products but does NOT prove a uniform bound of nN_h or its integral.

## 3. Additional actual middle-pressure output source-only gate

Start with actual high donor v after chosen low donor payment (or full u if none). Do not combine with differently projected high-high Reynolds tensor unless recomputed. Split actual pressure output H_h=H_m+H_r with H_m=P_{≤B}H_h and H_r=(1−P_{≤B})H_h, actual smooth low filter supported |k|≤CB for this secondary split; B≥K permitted, B can depend on current U,Z. This is an instantaneous partition of an existing source, not a new E_h storage. Thus source split requires no B′ in PS; derivative in diagnostic Gram above does.

C_h(v)=−⟨H_h,T_vR⟩. Actual middle C_m(v)=−⟨H_m,T_vR⟩, linear complement exact. From |phat|≤C U (Reynolds L1) and radial integral |k|² over output ball, ||H_m||∞≤C U B⁵. Also
 ||T_vR||₁≤2||u||₄||v||₄||∇u||₂≤C U^(1/4) Z^(5/4),
uniform smooth multiplier v in L4, full R rank one. Original normalized C coefficient ξ/(4ν³c²Z) per ds is ξ U/(2ν²Z²)dt. Therefore
 ∫ w ξ |C_m(v)|/(4ν³c²Z) ds ≤ Cν∫ U^(9/4) B⁵ Z^(−3/4) dt,
which is finite by original ∫Zdt whenever actual U^(9/4)B⁵≤C Z^(7/4). In particular B^5≤C Z^(7/4) suffices using U≤U0 (dimensioned constants). This extends actual unweighted transport source output radius beyond earlier K^5≤C Z in large-Z regimes. No cost from D_h, no future U lower bound. If earlier first-gradient decomposition already pays some terms, this is a **different source partition**; do not subtract H_m full C again without restoring overlaps. Choose outer output split first then apply low-donor/low-velocity gates to H_r portion (their multiplier proofs still uniform for suitably separated smooth cutoff families; direct physical identities apply at instantaneous filter).

The uncentered geometric part G_0=−AA^T−ω⊗ω has ||G_0||₁≤2Z, so ∫wξ|⟨H_m,G_0⟩|/(2ν²c²Z)ds≤Cν∫ U²B⁵/Z dt finite if U²B⁵≤C Z². Joint selector min of both conditions is allowed, and at large Z B^5~Z^(7/4) with U0 constants suffices. **Centered** part −(1+κY)θ ω⊗ω must still be kept signed; its actual L1 estimate has coefficient (1+κ|Y|), unbounded in unclosed history. No proof jointly absorbs this factor. Existing D_h remains whole (or original exact square reassembled with true reduced source); no low-D_h claim twice.

Thus a true additional pressure-output sector is paid directly, without inventing a positive Gram stock. All-high residual and centered pressure remain.

## 4. Exact harmonic record endpoints, overlaps and incomplete layers

As proved 457cfdd6, J=I+S_p=L+G+V_off+S_p−G(χ0) with L=log running product record/B0, G=(χ−1−logχ) on χ>1 else zero, V_off=∫[(χ−1)+−L_s]≥0. For w=(1+L)^−1, exact
 ∫w J_s=log(1+L)+[w E]_0^s−∫ w_s E, E=G+V_off+S_p≥0.
For actual successive record hitting levels k, define τ_k=inf{s:L(s)≥k}, use half-open disjoint intervals [τ_k,τ_{k+1}) and last incomplete [τ_n,s]; if level never attained omit. Full history before first layer included; across each layer exact ∫wJ_s=log[(1+L_b)/(1+L_a)]+[wE]_a^b−∫_a^b w_s E. Endpoint terms telescope **only** on union of chronological adjacent layers, with actual gaps included. If other overlapping episode weights are used, choose measurable partition of unity to sum original source exactly once; if differentiated stocks use AC partition or measure-valued jumps, derivative of weights retained, ∑weight_s=0 on common identical stock. Different stocks retain actual jump. Cannot infer a positive cost per episode from PSD Gram derivative; only the full nonnegative endpoint/reaction in this identity establishes harmonic record lower bound. No need finite episode count. On each compact prefix absolutely continuous and exact; positivity yields lower bound uniform under limits even s→∞. Missing upper bound on whole signed wJ_s not replaced by assumed control of diagnostic M.

GLOBAL REGULARITY — OPEN.
