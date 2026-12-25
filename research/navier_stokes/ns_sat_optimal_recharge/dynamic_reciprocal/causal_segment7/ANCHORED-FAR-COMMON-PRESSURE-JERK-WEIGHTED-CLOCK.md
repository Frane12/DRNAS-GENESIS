# Full material far pressure jerk: exact stress identity and weighted signed common receiver clock
A true auxiliary weighted SIGNED far-jerk bound on adaptive small pair radii, with actual common pressure receiver and all moving terms retained. This is not an absolute far jerk estimate, not the unweighted critical master source, and no new D3 debit.

## 1. Exact material derivative of actual far pressure stress
Write Σ_ij=u_i u_j, a=−g+νΔu, g=∇p actual full Poisson gradient. Let K_F(z,t) be any smooth far source kernel, e.g. original (1−η(z/Rfar_j))∂³G with fixed shell radius Rfar_j=R_* s_j^β, β>0 as in old far source allocation. Its convolution g_F=K_F*Σ is the actual far gradient piece (truncation need not separately be a pressure potential). With material derivative at x, D_t=∂t+u(x)·∇x, exact stress identity
D_t Σ=a⊗u+u⊗a=−g⊗u−u⊗g+νΔΣ−2νΣ_i ∂_i u⊗∂_i u.
Integrating the Euler transport term by parts gives
D_t g_F = (∂t K_F)*Σ + ∫∇K_F(z)·[u(x)−u(x−z)] Σ(x−z) dz
+ν (ΔK_F)*Σ−2ν K_F*(Σ_i∂_i u⊗∂_i u)−K_F*(g⊗u+u⊗g).
Every stress contraction has its original indices. No pressure sign assumption. For original fixed far source Rfar_j, ∂t K_F=0. If source radius moves, derivative of its cutoff must be retained, and opposite complementary near derivative cancels only when both included. These are exact full NS material jerks, not an externally prescribed acceleration. Previous bound ||g_F||∞≤CE Rfar_j^-4 is not by itself a bound on D_tg_F; last pressure-stress term and transport can have large derivative.

## 2. Actual common pressure receiver and signed material jerk telescope
At actual pair U,V, d=U−V, n, A_n=κI+3nnᵀ, h the full homogeneous map (or fixed soft cap with bounded D²h), set C_h=Dh(U)−Dh(V) and actual common acceleration coefficient
L=C_h^T A_n d.
Then derivative of critical B=δhᵀ A_n d with respect to common endpoint acceleration m_a=(a_U+a_V)/2 is L·m_a. On exact scalar axis this is q²W_m m_a along its actual axial direction. No b/angle division. Bounds |L|≤C|d|² and
|D L|≤C[|d|(|a_U|+|a_V|)+|d|³/ρ]
follow by product rule, bounded D²h, Dd=δa and DA_n=3(Dn nᵀ+n Dnᵀ), Dn=z/ρ.
For actual shell K_j^{pair}=χ_jρ^-3, let selector A_j(t)=ζ_j(t) θ_a(r_j/d_eff(t)), where θ_a fixed smooth nonincreasing small-pair cutoff supported r_j≤C d_eff, constant one below a smaller threshold, derivative only r_j∼d_eff; d_eff=max(d_ad,Q^-3/2), d_ad²=(Z+a_clock)/(ZA2). The old exterior ζ_j is monotone. These are explicitly an auxiliary weighted jerk clock, not a new mask asserted in original R_rem. Let far mean jerk j_F=(D_t g_F(U)+D_t g_F(V))/2. Exact material pair integration by parts:
∫₀ᵗ∫ A_j K_j^{pair} L·j_F
=[∫ A_j K_j^{pair} L·g_{F,m}]_0^t
−∫ A_j K_j^{pair} (D L)·g_{F,m}
−∫ D(A_j K_j^{pair}) L·g_{F,m},
g_{F,m}=(g_F(U)+g_F(V))/2.
Here D acts on positions, actual weights and all time dependence, including any source-radius derivative through g_F inside the first identity. Pair divergence-free integration exact; D K_pair=q(χ'_jρ^-3−3χ_jρ^-4), D A_j includes ζ'_j and θ'_a(-r_j d_eff'/d_eff²). This is signed, not a claim that far material jerk is absolutely bounded.

## 3. Uniform weighted auxiliary sector
Multiply each shell by fixed extra s_j^η, η>4β+2/3. Use original far kernel sup bound ||g_F||∞≤C E Rfar_j^-4 ≤ C E s_j^-4β. Endpoints of the weighted pairing bounded by CE² s_j^(η−4β) since ∫_X |d|²≤4||u||₂² and pair annular normalization. ζ'_j TV≤1 yields same uniform sum.

On small-pair selector r_j≤C d_eff, actual increment bound and full acceleration norm give
∫ |D L|_X ≤ C [r_j sqrt Z (Z^(3/4) A2^(1/4)+ν sqrt A2)+r_j^-1∫|d|³].
Pressure acceleration term with d_ad:
d_ad Z^(5/4) A2^(1/4)=sqrt(Z+a_clock) Z^(3/4) A2^(-1/4)≤ C E^(1/4)(Z+a_clock)^(3/4), since A2≥Z²/(2E). Floor contribution Q^-3/2 Z^(5/4) A2^(1/4)≤C Z^(1/4) a_clock^(1/4) using A2=M² a_clock and Z≤Z0Q. Viscous term r_j sqrt(ZA2)≤C sqrt(Z+a_clock). Cubic term, and same radial K_pair derivative term, satisfy
r_j^-1∫|d|³ ≤ C r_j² Z^(3/4) A2^(3/4)
≤ C R0^(1/2) (r_j² ZA2)^(3/4) ≤ C (Z+a_clock)^(3/4).
Here ∥∇u∥3≤Z^.25 A2^.25, and d_eff² ZA2≤C(Z+a_clock) exact. Sum shell weights s_j^(η−4β) then time by existing ∫Z,∫a_clock, finite T. No additional force/jerk sign.

On θ_a derivative transition r_j∼d_eff, only boundedly many dyadic j occur at each time. Weight s_j^(η−4β)≤C d_eff^(η−4β). Since η−4β>2/3, and d_eff≤C R0 on transition, use actual energy-paid clipped total variation of d_ad^(2/3) (ANCHORED-RELATIVE-ADAPTIVE-VARIATION-SCALAR-BOUNDARY.md) to bound ∫ |d_ad'/d_ad| d_ad^(η−4β). At record floor d_eff=Q^-3/2, log derivative is −(3/2)Q'/Q; Stieltjes integral of Q^[-(3/2)(η−4β)] dlogQ finite. Cap equality handled a.e. by local AC. Thus all cutoff/moving terms uniformly controlled.

Consequently
sup_{t<T}|∫₀ᵗ Σ_j s_j^η∫∫ ζ_j θ_a K_j^{pair} L·j_F |≤C_T
uniform in record and scale counts. This genuinely bounds the signed common far-pressure jerk on the stated auxiliary small-pair weighted sector of the same fluid history. It neither proves ∫|jerk| nor controls arbitrary extra measurable time selectors, whose derivatives may not be bounded.

## 4. Exact limitation for critical master
The additional dyadic factor s_j^η is essential in this proof; no unweighted pressure jerk uniform bound follows. On active outer pair radii the same endpoint/receiver derivative bound need not be controlled by energy (r_j² Z and actual acceleration covariance can be large). For critical B/ρ³ or q²W-weighted jerk, full material derivatives of B or W carry additional acceleration/covariance and endpoint terms. Previously closed far pressure FORCE does not imply finite jerk absolute action. No new allocation in actual pre-existing R_rem ledger, no spending common square or D3. The common pressure source-radius extension is separate and pressure-specific; current auxiliary jerk clock does not replace the remaining critical common/relative production. Global regularity open.