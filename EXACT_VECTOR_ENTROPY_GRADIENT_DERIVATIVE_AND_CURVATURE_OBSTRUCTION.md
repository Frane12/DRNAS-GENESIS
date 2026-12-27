# Vector convex entropy gradient evolution: genuine joint terms and curvature obstruction

Status: PROVED exact derivative identity and explicit signed curvature residual for the already-owned convex orientation entropy. OPEN uniform cumulative F2/pressure control. No new J_E/A or D3 spending.

Use actual ω, q=Sω, ℒ=D_t−νΔ, A_mat=∇u, ℒω=q. Φ(w)=sqrt(|w|²+a)−sqrt a for fixed a>0. Prior exact entropy controls ν∫∫ Σ_i D²Φ(ω)[∂iω,∂iω] by energy, where this integrand is F1/sqrt(|ω|²+a). Ask whether its own derivative gives a free weighted F2 control. It does not by convexity alone.

Let X_i=∂iω, H_il=∂ilω and positive definite G=D²Φ(ω) (a>0). Exact ℒX_i=∂i q−Σ_k A_ki X_k. Differentiate the local entropy gradient density J_loc=Σ_i G[X_i,X_i], use product chain with no assumed sign:
 ℒJ_loc
 =2Σ_i G[X_i,∂i q−Σ_k A_ki X_k]
  +Σ_i D³Φ[q,X_i,X_i]
  −νΣ_il D⁴Φ[X_l,X_l,X_i,X_i]
  −4νΣ_il D³Φ[X_l,H_il,X_i]
  −2νΣ_il G[H_il,H_il].
All q,gradient q and actual deformation retain physical sign; q evolves with full material pressure as prior. In material labels use actual metric; spatial derivative Hessian here physical. For weighted/partial masks include product derivative and diffusion interfaces; no reset.

Define Γ_il=G^(-1) D³Φ[X_l,X_i,·], legitimate here at each a>0 but no uniform inverse bound as |ω| grows. Complete the genuine mixed Hessian terms:
 −2ν G[H,H]−4νD³Φ[X_l,H,X_i]−νD⁴Φ[X_l,X_l,X_i,X_i]
 =−2ν G[H+Γ,H+Γ]+ν{2G[Γ,Γ]−D⁴Φ[X_l,X_l,X_i,X_i]}.
This is an algebraic identity, not a sign assertion for the residual. It explicitly exposes a nonlinear vector-curvature reaction in the same functional.

At a point w=ω, R=|w|², r=sqrt(R+a), G has radial eigen a/r³ and transverse eigen 1/r. For any vector b⊥w, set both directions X_l=X_i=b. Exact Taylor derivatives:
 D³Φ[b,b,·]=−|b|² w/r³,
 D⁴Φ[b,b,b,b]=−3|b|⁴/r³,
 Γ=−|b|²w/a,
 G[Γ,Γ]=|b|⁴R/(a r³).
Thus the residual equals (2R/a+3)|b|⁴/r³>0 for nonzero b. It is not a universally nonpositive Hessian correction; at high density its coefficient may grow relative to transverse diffusion. Similarly for unit radial direction n, D³Φ[n,n,n]=−3a|w|/r⁵, D⁴Φ[n,n,n,n]=3a(4R−a)/r⁷, so 2G[Γ,Γ]−D⁴Φ=3a(2R+a)/r⁷>0. Both calculations are exact tensor identities, not NS counterexamples. They demonstrate that the already-paid first-level convex entropy price cannot be differentiated and treated as automatically coercive second-level curvature dissipation.

On compact prefixes with verified H3 envelope and integrated H4, the original signed derivative terms can be controlled in time by actual norms (as previous note 54d0337278f8dc96338e79ad6654dfce0201e8854f corrected reference: 54d0337278f8dc96338e79ee1b7c442deaac041d; all needed derivatives of Φ bounded for fixed a). This does not produce uniform future bounds or imply cancellation of positive residual over arbitrary reactivations. Actual pressure, q-production, orientation/deformation and cross terms must be controlled jointly. Do not spend the original first-level entropy dissipation again as a new F2 reserve, nor replace I_b by this open derivative problem. GLOBAL REGULARITY — OPEN.
