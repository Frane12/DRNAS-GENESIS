# CORE-COMPOSITE-BRIDGE08 — signed two-point geometry and energy-paid spectral cutoff
13 December 2026. Analytic extension of BRIDGE07. No additional DNS launched. R³ global regularity OPEN.

Assume smooth real divergence-free unforced NS on R³, sufficiently decaying or with norms and approximations justifying the pair integrals, E=||u||₂²/2, A=||Λ^(1/2)u||₂²/2, Z=||∇u||₂²/2, B=||Λ^(3/2)u||₂²/2. P=−<Λu,(u·∇)u>, E'=−2νZ, A'=P−2νB. Let a=19/84, d=149/84 so a+d=2. Define v=P_{|ξ|≤K}u,w=u−v,A_h=||Λ^(1/2)w||₂²/2. Split the advector only: P=P_v+P_w, P_b=−<Λu,(b·∇)u>. Leray pressure drops out by solenoidality. All cross-scale terms retained.

## 1. Direct energy-paid bound
For the unitary Fourier convention, ||v||∞≤K^(3/2)√E/(√3 π) by Cauchy–Schwarz over the ball. Thus P_v≤2K^(3/2)√E Z/(√3 π).
Hölder (3,3,3) and homogeneous H^(1/2)→L³ embeddings give |P_w|≤C_H√A_h B, C_H=2√2 C_s³ with C_s large enough for scalar/vector/tensor versions. This constant is independent of K, ν and u. Therefore if C_H√A_h≤dν, A'+aνB≤2K^(3/2)√E Z/(√3 π).
For any measurable finite cutoff K(t) satisfying that tail criterion almost everywhere:
A(t)+aν∫₀ᵗ B ds≤A0+1/(√3 πν)∫₀ᵗ K(s)^(3/2)√E(s)(−E'(s))ds.
For a fixed K, RHS=A0+2K^(3/2)/(3√3 πν)[E0^(3/2)−E(t)^(3/2)]. No time horizon in this bound. This is conditional; finite total E does not control the cutoff weighted energy integral. For an adaptive cutoff, fix any reference wavenumber K_ref>0 and take the first K_j=K_ref 2^j, j=0,1,2,..., with A_h≤(dν/C_H)^2; this minimum exists on each smooth state because the high tail tends to zero as j→∞. Specifying the lower end of the dyadic grid avoids an undefined 'first' scale when the full A is already small. A finite integral through a finite T implies uniform A and integrable B and hence standard strong continuation (e.g. H^(3/2) dissipation gives L²_t H^(3/2), interpolate with L∞_t H^(1/2) for Serrin L^4_t L^6_x). No unconditional closure.

## 2. Exact signed pair geometry for low advection
Let Λ=(-Δ)^(1/2), c>0 its standard singular integral normalization, δu=u(x)−u(y), r=x−y. A=c/4∫∫ |δu|² |r|^(−4) dxdy. Define the probability measure dμ_u=|δu|²|r|^(−4)dxdy / ∫∫|δu|²|r|^(−4)dxdy (A>0). For divergence-free v, integration by parts in x,y in the Gagliardo form gives
P_v=−c∫∫ |δu|² [δv·r]/|r|^6 dxdy,
P_v/A=−4∫ q_v dμ_u, q_v=(δv·r)/|r|²=∫₀¹ e^T S_v(y+θr)e dθ, e=r/|r|, S_v=(∇v+∇v^T)/2.
For rigorous justification use smooth radial truncations then limit (or smooth Schwartz approximation); δv is Lipschitz and A finite so the final integral is absolute. Low advection does not have a definite sign. It probes longitudinal strain weighted by the critical velocity increment, and signed cancellation is preserved. Define g_K=−4∫ q_v dμ_u, s_K=ess sup_x max(0,−λ_min(S_v(x))). Then g_K≤4s_K≤4||∇v||_{∞,op}; unitary Fourier Cauchy–Schwarz yields ||∇v||_{∞,op}≤K^(5/2)√E/(√5 π). Also g_K≤2K^(3/2)√E Z/(√3 π A). Take the minimum of the two bounds, or keep exact g_K.

## 3. Composite memory
M=log(A/A0)−a/2 log(E/E0). Exact M'=g_K+P_w/A−2νB/A+aνZ/E.
On the tail condition above:
M'≤g_K−aν(B/A−Z/E)
≤ min(4s_K,2K^(3/2)√E Z/(√3 π A))−aν ZE/A² [Z/E−(A/E)²].
Last inequality follows B A≥Z² by Cauchy–Schwarz of radial moments. The nonnegative defect splits B/A−Z/E=(B/A−Z²/A²)+(Z²/A²−Z/E), preserving shape and width. A sharper signed alternative replaces tail condition by P_w≤dνB directly; it is weaker as a condition, not an unconditional bound. No RAW positivity assumed; no duplicate allocation of viscous reserve.

On the endogenous clock Ω=A^(5/2)/E², τ'=Ω, low geometric contribution g_K/Ω≤4/(√5 π)(K/k_*)^(5/2) with k_*=A/E. Thus if K/k_* bounded and tail criterion holds, memory increment over a finite intrinsic-clock interval is bounded. But this does not establish a uniform cutoff ratio, cumulative phase cancellation, or finite total intrinsic time. In particular Ω may diverge as a finite physical endpoint is approached.

## 4. Research target and limitations
The central missing assertion can be expressed as an upper bound on the weighted cutoff energy expenditure ∫ K^(3/2)√E(−dE) or on the signed geometric-memory integral with tail reserve. At a hypothetical finite singular time T, any fixed cutoff must violate the small-tail condition arbitrarily close to T; otherwise the estimate gives continuation from a late smooth time. This is a necessary signature, not impossibility of singularity. For periodic average norms the R³ integral constants and kernel must be replaced with corresponding lattice/periodized versions; do not claim a numerical verification here. Existing BRIDGE07 simulation continues independently.


Audit clarification, 13.12.2026.: the dyadic convention above was made explicit in CORE-AUDIT-BRIDGE11. The estimates and constants are unchanged.

