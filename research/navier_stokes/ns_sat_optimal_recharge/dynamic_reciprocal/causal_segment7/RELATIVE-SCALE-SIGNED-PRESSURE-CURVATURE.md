# Signed pressure and viscosity contributions to relative scale curvature
Companion to RELATIVE-SCALE-CONTRACTION-ENERGY-VARIATION.md. Same NS history, no new dissipative debit. Use G=∇u, S=sym G, Ω=skew G, K=∇²p_phys. Material identities D_t ω=Sω+νΔω and D_t S=−S²−Ω²−K+νΔS. Since Ωω=0 and advective integral cancels, exact
P′=∫ |Sω|² − ωᵀKω + ν(2 Δω·Sω + ωᵀΔS ω).
Here pressure trace is Δp=−tr(G²); separate −ωᵀKω=−ωᵀK⁰ω+(tr G²)|ω|²/3. Neither pressure part has a fixed sign. Z″=2(P′−νA′), preserving signed exchange rather than assigning pressure work as new viscosity. Normalization Z=||ω||², A=||Δu||².
For A′=2(N2−νA3) define the bilinear differential contraction C(a,b)=(Δa·∇)b+2Σ_i(∂_i a·∇)∂_i b. Then N2=−⟨Δu,C(u,u)⟩ and exact linearization in any smooth tangent X:
L_u(X)=−⟨ΔX,C(u,u)⟩−⟨Δu,C(X,u)+C(u,X)⟩,
N2′=L_u(u_t). Split actual X=u_t into X_adv=−(u·∇)u, X_p=−∇p_phys, X_ν=νΔu (sum solenoidal; individual pieces not assumed solenoidal). A3′=2⟨∇Δu,∇Δu_t⟩, its pressure part zero by solenoidality of ∇Δu and integration by parts. Hence
A″=2Σ_X [L_u(X)−2ν⟨∇Δu,∇ΔX⟩].
All X enter the same sum with their actual signs; no independent sign imposed on L_u(X_p), L_u(X_ν), or the transport piece. This is equivalent to the full Leray jet formula, not a local pressure model.
On smooth record branch let γ=3 if M=Z increasing, else γ=1. p=A′/A, q=γ Z′/Z, p′=A″/A−p², q′=γ[Z″/Z−(Z′/Z)²], weights w=Z/(Z+a), v=a/(Z+a).
Then exact σ′ = [w A″/A + vγ Z″/Z −w p²−vγ (Z′/Z)²−wv(p−q)²]/2. For σ≠0,
χ_rel=1+2[wv(p−q)²−w p′−v q′]/(wp+vq)².
The relative rate variance is a genuine nonnegative algebraic contribution to χ_rel (nonpositive contribution to σ′); it measures mismatch of the two reciprocal scales, not an extra physical energy sink. Only the complete signed p′,q′ determine the outcome. At σ=0 use nonsingular σ′ formula; at record switch account for jumps as in parent note. The conditional threshold 1/3 and uniform energy-paid d^(2/3)σ_+ theorem require no assumed pressure sign. This supplement does NOT bound unweighted scalar R_rem or declare global regularity. Existing 3/4 D3 untouched.
