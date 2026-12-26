# Joint projected nonlinear force: exact gradient-feedback and finite weighted power
25 Dec 2026. Supplement to joint scalar radial transport master. It tracks actual common helically decomposable nonlinear force W=P_Leray(u×ω) in the FULL unforced 3D NS, not a surrogate enstrophy law. No new D3 expenditure or claim of unconditional brake.

## 1. Exact evolution of the force creating scalar production
u_t=W+νΔu, ω_t=curl W+νΔω, since full actual pressure is already eliminated via Leray. W=P(u×ω), commutation of fixed Leray with time and spatial derivatives gives
 W_t−νΔW=P[W×ω + u×curl W − 2ν Σ_i (∂i u)×(∂i ω)].
This follows by product Δ(u×ω) including all cross gradients. No projected nonlinear product discarded. On every smooth prefix the exact full force energy identity is
 (1/2) d||W||₂²/dt + ν||∇W||₂²
 = −∫ Wᵀ S W − 2ν Σ_i ⟨W,(∂i u)×(∂i ω)⟩.
Indeed ⟨W,W×ω⟩=0 pointwise, and u×curl W=(∇W)ᵀu−(u·∇)W; incompressibility of u AND W gives ⟨W,u×curl W⟩=−∫ Wᵀ(∇u)W=−∫ Wᵀ S W. This identifies a real nonlinear deformation feedback and a true viscous gradient response of the actual force W. The cross term is signed and cannot be dropped. It is not the same as original critical D3. We do not debit or integrate ν||∇W||₂² separately in the main ledger: it has its own source and may not be finite from prior clocks.

For fixed helical/receiver output projection W_λ, exact forcing obtained by projecting full RHS, with viscosity ν||∇W_λ||²≥cνλ²||W_λ||². If projection moves in time add ⟨W_λ,(∂t P_λ) W⟩; projection nonlinear terms not assumed to cancel individually. The full scalar joint source is J(T)=⟨Ψ_T,W⟩, Ψ_T=Dh(u)T u+T h, so this is a genuine causal evolution of its force factor. But time evolution of Ψ_T and cross contractions also matter; do not infer monotonicity of J or a fixed lag before brake from W diffusion alone.

## 2. Finite weighted joint force power from existing energy and weighted palinstrophy
Actual Sobolev:
 ||W||₂≤||u||₆ ||ω||₃≤C Z^(3/4) A2^(1/4).
Use M=max past Z and a=A2/M²:
 ||W||₂²/M²≤C (Z/M) √Z √a≤C(Z+a).
Hence ∫_0^t ||W||₂²/M² ≤ C∫(Z+a) ≤ C_T uniformly on smooth prefixes and through all record episodes. This is a true positive weighted power of the joint pressure+transport force, not of its scalar receiving pairing alone. At any time after orthogonal output projection and a sum of disjoint projections, Parseval preserves the bound; no duplication by number of modes. It does NOT control the unweighted force power or its correlation with unbounded Ψ_T, and cannot alone yield the desired unweighted R_rem. The exact gradient identity in §1 contains the real unclosed nonlinear/cross-viscous force production, so do not simply rename it a proved dissipation lemma.

## 3. Relation to previously closed blocks
Thin same-helicity narrow self-bands, nearly collinear comparable output, and low-advector/full receiver sectors remain actual disjoint subshares of the full joint P+C reorganization. The above full W identity is not spent again on them. Superfine full scalar receiver high tail theorem a57042d... pays high receiving P,C,V without using W gradient energy. The remaining lower receiver stock is only in L^p_t (p<4/3), and its matching nonlinear and mixed-viscosity correlation is open. No monotone compensation, no assumed self-brake, no global regularity. Existing single ¾D3 whole.
