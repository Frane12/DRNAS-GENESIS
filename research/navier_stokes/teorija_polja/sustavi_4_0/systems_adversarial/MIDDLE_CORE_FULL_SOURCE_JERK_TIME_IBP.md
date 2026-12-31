# DRNAS — srednja jezgra: integracija pune sile po vremenu, trzaj i zajednički stres
31.12.2026. **GLOBAL REGULARITY — OPEN.** Direct implementation of the time integration-by-parts step proposed after [MID-LEVERAGE](MIDDLE_CORE_HEAT_RATE_SIGNED_LEVERAGE_BRIDGE.md). The old FORCE boundary (not just old velocity) is integrably removable in the existing signed numerator, without extra curvature. Remaining double-time work is an exact delay-weighted contraction of the full parabolic source derivative, including pressure and the product-diffusion term. This is a genuine identity and paid boundary, not the desired final upper bound. Protected ¾D₃ untouched.

## 1. Differentiate the full physical source, not a separately imagined donor
On a smooth unforced solenoidal R³ NS prefix, F=−Π div(u⊗u)=u_t−νΔu. The Leray projector Π and Δ commute. Hence the exact parabolic source derivative H is
    H := F_t−νΔF = −Π div[F⊗u+u⊗F−2ν Σ_j ∂_j u⊗∂_j u]. (1)
Proof: apply ∂_t−νΔ to u⊗u, retaining the product-rule term −2ν Σ_j ∂_j u⊗∂_j u. Equivalently
    H=u_tt−2νΔu_t+ν²Δ²u.
The raw pressure is already present in F=−u·∇u−∇p, and projections are full. In particular
    H_N=−Π div[F⊗u+u⊗F]
       = Π div[(u·∇)(u⊗u)+∇p⊗u+u⊗∇p],
    H_ν=2ν Π div Σ_j ∂_j u⊗∂_j u,  H=H_N+H_ν.
These are not separately signed or separately storeable sources. The product-diffusion term is NOT simply an extra negative dissipation in the pre-existing R_fresh. The full physical jerk u_tt occurs with both viscous cross terms in (1). Do not replace it by a backward difference of refitted profiles.

## 2. Exact time integration by parts in each source variable
At the actual endpoint t preserve the current P_mid(t), ancestor s=max(a,t−θ), θ=8 log D_R/(νK²), D_R=2+Z_R/Z_ref. Freeze the endpoint t, mask and s when integrating in v. For
    V(t,v)=P_mid(t)e^{ν(t−v)Δ}F(v)
we have
    ∂_v V(t,v)=P_mid(t)e^{ν(t−v)Δ}H(v).
No derivative of moving masks has been omitted: this is integration in the historical variable v with endpoint data fixed, not a t derivative. Integrate with weight t−v:
    f(t)=∫_s^t V(t,v)dv=b(t)+h(t),                     (2)
    b(t)=ℓ P_mid(t)e^{νℓΔ}F(s),  ℓ=t−s,
    h(t)=∫_s^t (t−v)P_mid(t)e^{ν(t−v)Δ}H(v)dv.
The other exact identity is f=ℓ P_mid F(t)−∫_s^t(v−s)P_mid e^{ν(t−v)Δ} H(v)dv; its terminal boundary is generally large, so use (2), NOT claim both boundaries small.

For the existing frozen signed bilinear B_t and linear ell_t of MID-LEVERAGE, let U(t,v)=P_mid(t)e^{ν(t−v)Δ}H(v). Performing the integration by parts in BOTH source variables gives
    B_t(f,f) = B_t(b,b)
               + 2∫_s^t (t−v) B_t(b,U(t,v))dv
               + ∫_s^t∫_s^t(t−v)(t−w) B_t(U(t,v),U(t,w))dv dw,
    ell_t(f)=ell_t(b)+∫_s^t(t−v)ell_t(U(t,v))dv.        (3)
All orderings, pressure masks, receiver contractions, and full negative D_0 of MID-LEVERAGE stay unchanged. These identities are signed, not positive-part integrals. Multiplying by the endpoint weight 1/[μ(1+ρ)] does not change the IBP. Fubini on finite smooth prefixes is justified by the bounded current donor mask. No claim that V(t,t) or B_t(f,f) has a definite sign.

## 3. Every new ancestor boundary in (3) is paid by heat, without further curvature
The existing source estimate gives
    ||Λ^(−3/2)F(s)||₂ ≤ C ||u(s)||₂||∇u(s)||₂ ≤ C_data sqrt(Z_R(t)).
The admitted donor support is K≤k≤2M with M,N≤C_data(1+Z/Z_ref) and K≥c_data(1+Z/Z_ref)^(3/10). Let e_b=||∇b||₂. By Fourier heat attenuation,
    e_b ≤ C ℓ M^(5/2) exp(−νK²ℓ) ||Λ^(−3/2)F(s)||₂.   (4)
For s=t−θ≥a and finite horizon T,
    e_b≤C_data(T) D_R^(−5)                            (5)
because ℓ≤T−a, M≲D_R and exp(−νK²ℓ)=D_R^(−8). For s=a and t≥a+δ (δ fixed inside the initial local regular interval), use F(a), not the growing record, in (4); exp(−νδK²) then beats every polynomial of 1+Z/Z_ref. The initial compact prefix is smooth and bounded.

The actual h=f−b satisfies ||∇h||₂≤C√Z+e_o+e_b, with e_o the already paid old velocity norm from MID-RENEWAL. Keeping the original donor and receiver gates, the same grouped-output estimate as in MID-RENEWAL bounds the WHOLE signed boundary contribution B_b=B_t(f,f)−B_t(h,h)+ell_t(b) by
    |B_b|≤C J_m [M³ e_b(||∇h||₂+e_b)+ν M^(3/2) N² e_b],
    J_m=sqrt(1+log(2+N/L)).
This includes both orders of the old–new cross and the old–old pair. On J_R, μ≥h₀ Z_R, L bounded below by the already proved adaptive thresholds. When s=t−θ, the numerator above is ≤C_data D_R^(−3/2) sqrt(log(2+D_R)); after division by μ it is ≤C_data D_R^(−5/2) sqrt(log(2+D_R)). When s=a and t≥a+δ, the numerator is uniformly bounded because the exponential in current K dominates M,N and current Z, including deep returns. The short compact initial prefix is bounded. Consequently
    ∫_(J_R) |B_b|/μ dt <∞                            (6)
on every finite maximal interval, uniformly on its prefixes. The tail tends to zero as t approaches that interval's endpoint. These are the new actual force-ancestor rub terms; this is NOT a second estimate of the old velocity terms. No allocation of any part of the remaining negative curvature.

## 4. Heat-aligned cost of the new JOINT evolved source is finite
Keep exactly the thermal rate norm q_t(v)=ν∫ k |vhat|²/D(k,t), D=(1−exp(−2νk²ℓ))/(2ν). On either late branch of the true ancestor s, νK²ℓ is bounded below: by 8log D_R for s=t−θ; by νδK_min² for s=a and t≥a+δ. Thus D≥c_data/ν on admitted k, and
    q_t(b) ≤ C_data ν² K^(-1) ||∇b||₂².
Equations (4)–(5) and the bounded current-Z branch show ∫q_t(b)dt finite on any finite horizon (these estimates on the late branch do not require J_R). Near a, θ has a positive lower bound on the smooth compact prefix; s=a and ℓ=t−a for sufficiently small t−a. Then b=O(ℓ) in its bounded current mask and D≥c k²ℓ on that mask, so q_t(b)=O(ℓ), also integrable.
By h=f−b, q_t's norm triangle and MID-LEVERAGE's all-time overlap bound,
    ∫ q_t(h) dt ≤ 2∫ q_t(f)dt+2∫q_t(b)dt <∞.          (7)
This is only the JOINT h from (1), including its pressure and viscosity; it is not two new budgets for the individual H_N,H_ν. The signed replacement R_H=B_t(h,h)+ell_t(h)−D_0 obeys
    W(t)=∫_(J_R∩[a,t]) R_fresh/μ
        =∫_(J_R∩[a,t]) R_H/μ + finite bounded error.
Hence every putative singular history requires the same signed divergence
    ∫_(J_R∩[a,t]) R_H/[μ(1+ρ)] ≥ (3/2)log(1+ρ(t))−C_data(T).   (8)
The sole open gap is unchanged in meaning, but now the actual signed input is the delay-weighted parabolic force derivative kernel with the boundary paid.

## 5. Check why separating the viscosity response by absolute values does not close
This is a failure check on the tempting inference that H_ν is paid just because ∫Z is finite. Let P_m be a dyadic output shell, and use the exact tensor product H_ν in (1). For a nonzero output k≈m at least one gradient factor has input frequency ≥m/4; decompose high×full and low×high so no missed products. Fourier Cauchy–Schwarz and shell volume imply
    ||P_m H_ν(v)||₂ ≤ Cν m^(5/2) z_m(v),
    z_m=||∇P_{≥m/4}u||₂ ||∇u||₂ .
Define h_ν by the delay-weighted Duhamel integral in (2) with H replaced by H_ν. Dropping the current mask/ancestor indicators only for this absolute estimate, the gradient shell norm is bounded by
    ||∇P_m h_ν(t)||₂ ≤ Cν m^(7/2)∫_a^t (t−v)e^(−νm²(t−v)) z_m(v)dv.
The time kernel r e^(−νm²r) has L² norm C(νm²)^(-3/2). Young L¹→L² on time and Cauchy–Schwarz in v give
    ∫ m^(-1)||∇P_m h_ν(t)||₂² dt
       ≤ C/ν (∫ z_m)^2
       ≤ C/ν (∫||∇u||₂²)(∫||∇P_{≥m/4}u||₂²).       (9)
The last tail tends to zero as m→∞ from ordinary energy on the same history. But (9) is a per-octave bound; ordinary energy alone does not provide summability of these cumulative tails across infinitely many dyadic shells. The right side counts each individual energy shell repeatedly for all lower cutoffs. One cannot infer even a separate finite critical norm of h_ν this way, much less the signed upper work. Equation (7) for the combined true source is not contradicted by this obstruction. Do not book the H_ν input as a new negative square or discard H_N pressure/transport cross terms.

## 6. Status and next action
DOKAZANO: (1)–(8) and the valid but nonclosing per-shell estimate (9). The term (3) with both H_N and H_ν and their mixed-time cross products is the only one to examine now. OPEN: show from that actual joint tensor evolution that the signed gain in (8) cannot diverge against finite (7), ideally as bounded temporal boundary terms plus a genuinely ordinary-energy-paid remainder. A magnitude-only shell sum fails the audit above. No new masks, no new functional reserve, no global regularity claim. NEMESIS can replay (2) at the same fixed endpoints, computing H via both the true Leray tensor formula and actual jerk, with temporal refinement and original signed D_0 intact. No new numerical PASS claimed. ¾D₃ netaknuto.
