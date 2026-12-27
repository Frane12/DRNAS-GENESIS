# Common pressure jerk: full Poisson commutator and exact competition of common vs relative pressure
26 Dec 2026. Preserve exact axial sign lemma and general 3D pair form from 596b63d..., original full one-history NS. No new D3 expenditure. The full common-pressure jerk is SIGNED; it need not remain negative.

## 1. Complete material jerk from full Poisson pressure
Let G=∇u, S=sym G, Ω=skew G, K=∇²p, q_p=tr G² (NOT pair longitudinal q). Full Poisson −Δp=q_p, full material gradient D_t G=−G²−K+νΔG. Since tr S=0, tr G³=tr S³+3tr(SΩ²)=tr S³+3ωᵀSω/4, tr(GK)=S:K⁰. Therefore exact source decomposition
 D_t q_p=f_S+f_ω+f_K+f_ν,
 f_S=−2 tr S³,
 f_ω=−(3/2)ωᵀSω,
 f_K=−2 S:K⁰,
 f_ν=2ν tr(G ΔG)=2ν S:ΔS−ν ω·Δω.
K actual full Poisson Hessian, not an independently specified tensor. Viscous source not pointwise nonpositive. Eulerian −Δp_t=−div(u q_p)+Σ f_i. Material −ΔD_t p=Σ f_i−[(Δu)·∇p+2∂_i u·∇∂_i p] (same exact commutator, no dropping).
Introduce T_ij=∂i∂j(−Δ)^−1, gradient of physical p determines sign. Actual pressure jerk j_p=D_t(−∇p)=−∇p_t−Ku. Componentwise this is EXACT
 j_p = C_tr − ∇(−Δ)^−1(f_S+f_ω+f_K+f_ν),
 C_tr,i=Σ_j [T_ij,u_j] q_p
        =Σ_j{T_ij(u_j q_p)−u_j T_ij(q_p)}.
Equivalently C_tr is the signed transport commutator from full Poisson evolution. In its Newtonian Hessian kernel the distributional local delta term cancels, leaving true velocity increment (u_j(y)−u_j(x)) against the principal-value kernel and q_p(y); at finite smooth times the near integral is absolutely integrable by |δu|=O(r). Constant Galilean advection vanishes exactly. This is a physical cancellation, not a pressure sign. Individual f_i contributions need not share sign or yield negative common acceleration. On periodic cube set mean-zero pressure gauge (gradient eliminates constant), on R³ use full decaying pressure inverse, all source operations standard on already smooth decaying fields. Full time derivative includes every generated cubic Fourier mode from S³,S:K and u q_p; do not truncate to initial velocity support.
In exact axial symmetry (fixed n) m″_p=n·(j_{p,U}+j_{p,V})/2. For arbitrary 3D pair take vector common acceleration, jerk; differentiating projection n·(a_{p,U}+a_{p,V})/2 adds n′·(a_{p,U}+a_{p,V})/2. Keep the angular/orientation terms and the earlier matrix secant formula, never divide by transverse speed or assume axial sign away from the invariant subspace.

## 2. Actual common/relative competition controls the raw pressure sign
Use exact amplitude W(m,q), common scalar velocity m, longitudinal q<0 on axis, W_m and W_q from convex capped secant; q W_q≥0. Let m_p=m′_p, q_p^rel=q′_p denote actual endpoint common/relative pressure accelerations (to avoid confusion with Poisson q_p above write Q_p=q′_p). On q<0, Q_p>0, m_p>0, m>0 the common positive feed and relative opposing part are
 C_p=q² W_m m_p,
 O_p=−q Q_p A, A=2W+qW_q≥0,
 P_B=C_p−O_p.
This is strict sign decomposition when W_m>0 (if m or m_p has opposite sign, retain signed formula); no forced sign of net pressure. Positive pressure despite longitudinal opposition requires C_p>O_p. The ratio C_p/O_p only defined for O_p>0, no transverse or angle denominator; use cross-multiplied identities otherwise.
True full time derivative uses q′,m′ TOTAL, m″_p,Q′_p from actual pressure jerk:
 C_p′=2q q′ W_m m_p + q² (W_mm m′+W_mq q′)m_p + q²W_m m″_p,
 O_p′=−q′ Q_p A −q Q′_p A −q Q_p A′,
 A′=2W′+q′W_q+q(W_mq m′+W_qq q′).
 Ratio′=(C_p′ O_p−C_p O_p′)/O_p²; P_B′=C_p′−O_p′. Thus common pressure jerk and relative pressure jerk are two separate signed physical responses; shrinking q and growth of A change the relative weight too. Multiplying by ρ^-3 gives actual critical pressure source P_S, whose derivative adds +3b P_S. No normalization counted as new physical energy.

## 3. Actual two prior full material samples (no new dense continuation claim)
Direct numerical evaluation of known order3 endpoint jets from 049789... /596b63... .5615 and .600:
.5615 C_p=14.26866633,O_p=11.18736910,C/O=1.27542644; C_p′ contributions (q change, W_m change, common p jerk) =−10.20345388,+.80061955,−21.97002859; total −31.37286293. O_p′ contributions (q change, relative p jerk, A change)=−4.00001661,+77.73856669,+10.09760258; total +83.83615266. Raw P_B′=−115.20901559; ratio′−12.36212976.
.600 C_p=12.96477135,O_p=14.28236441,C/O=.90774685; C_p′ contributions −11.79744520,+.63038075,−24.82261778; total−35.98968222. O_p′ contributions −6.49820220,+71.56837486,+11.69177185; total+76.76194451. Raw P_B′=−112.75162674; ratio′−7.39864162.
These agree with original exact full modal pressure derivative output to roundoff. Thus on these fields common feed is not yet extinct but declining (main term common material pressure jerk), relative opposition increasing (main term relative pressure jerk). The complete decomposition of j_p INTO the five Poisson terms of §1 is a separate actual native audit, not inferred from these endpoints alone. No claim sign persists through unsampled intervals. CORE actual periodic counterexample with positive common jerk and opposing relative pressure is under independent archive; no forced later brake.

## 4. Far common pressure source: disjoint alternative absolute estimate, not jerk bound
On actual homogeneous scalar pair source the amplitude derivative of averaged Dh contracted against d⊗d has endpoint material acceleration coefficients bounded by C |δ_y u|² because D²h bounded (both original homogeneous / fixed cap, weak interpretation at zeros), and K angular coefficients bounded. In axial reduction this includes q² W_m times common pressure acceleration, with W_m bounded by 2c. For fixed original source-far cutoff R_j^far=R_* s_j^β, β<1/5, full pressure source component g_far uses original far third Newton derivative kernel. ||g_far||∞≤C E (R_j^far)^−4, since total stress L1≤2E. Hence on each physical receiving pair annulus r_j, after actual spatial integration,
 ∫∫ χ_j ρ^-3 |δ_y u|² (|g_far(U)|+|g_far(V)|) ≤ C r_j² Z E (R_j^far)^−4.
The series Σ s_j^(2−4β) converges uniformly; time ∫EZ finite. This isolates an already paid far pressure source's COMMON amplitude subshare, so it is an alternative finer decomposition, NOT a new independent credit on top of existing far closure. Extra receiver projections/strong mask cannot be commuted through nonlinear amplitude; if reconstructing projected full master use earlier exact source decomposition and overlaps, not claim this local component identical to every projected operator.
On true near physical pair subset r≤C d_eff, ||δu||₄²||g||₂≤C r² Z A2, sum ≤C(Z+a), previously paid adaptive pair sector. Strong/outer near common amplitude weighted source outside these controls remains genuinely unbounded by this proof. A bounded far pressure action is NOT automatically bounded material jerk or jerk multiplied by critical weight: differentiating gives extra material transport and actual changing endpoint coefficient. 
For nondegenerate full 3D retain matrix averaged Dh and its exact endpoint transport; no invalid axial signs extended. High excess amplitude convex transport/viscous theorem 36fd177... controls actual W without q² factor, not the critical amplitude pressure above. No uniform bound on q²-weighted common pressure near remaining scale, no new D3 debit, no proof of global regularity.
