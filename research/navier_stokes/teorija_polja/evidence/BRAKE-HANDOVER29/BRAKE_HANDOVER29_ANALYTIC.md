# BRAKE-HANDOVER29: an exact partial handover, not a proof of regularity

Use smooth unforced whole-space NS, E=||u||²/2, Z=||ω||²/2, D=||∇ω||², P=∫ω·Sω, F=(P−νD)/Z², dτ=Zdt, M(t)=max_{s≤t}Z(s). Off vorticity zeros let r=|ω|, ξ=ω/r, α=ξ·Sξ, T=|(I−ξξᵀ)Sξ|², h_p=ξ·(∇²p)ξ. Define G_D=D' nonlinear part and L=||Δω||²; D'=G_D−2νL. Write V_P=2∫Δω·Sω+∫ω·ΔSω, so

    P'=∫r²(α²+T−h_p)+νV_P,
    F_τ= Z⁻³[∫r²(α²+T−h_p)+νV_P−νG_D+2ν²L]−2F².

The local material term −α² is physical, in D_tα=−α²+T−h_p+viscous geometry. Global −2F² is instead normalization, not viscosity. Destroying the dissipation stock creates the positive contribution +2ν²L in the F budget. Transport vanishes only after full-space integration; the stock below has zero threshold-boundary flux as proved in RECHARGE-COST29.

## Exact partial handover on the entire flow

For a=α_+, W_j=∫r²a^j, K=(W₃/2)^(1/3)M^-4/3, define
`q=Z/M, w=q^(4/3), L_K=K W₄/(3 Z W₃)` for W₃>0. GEOM25 gives

    K_τ=−L_K−(4/3)K(log M)_τ+R_K,

with R_K the signed turning/pressure/joint-viscous residual. Hölder gives
`W₂/Z³≤2K²q^(-8/3)` and `L_K≥K²q^(-4/3)/3`. Therefore the entire favorable-alignment quadratic term in P' is paid by the genuine material quartic loss:

    w · Z⁻³ ∫r²α_+² ≤ 6 L_K.

The coefficient 6 is the sharp coefficient of this algebraic moment comparison (constant positive alignment in the probability measure r²/(2Z)); no claim of saturation by a finite-energy PDE field. The derivative of the positive-growth stock is

    (wF_+)_τ= w1_{F>0}(P'−νD')/Z³
                −(2/3)wF_+²−(4/3)wF_+(log M)_τ.

In the sum wF_++6K, eliminate the complete favorable-alignment source by the exact inequality above, leaving the normalization loss and signed residual

    (wF_++6K)_τ+(2/3)wF_+² ≤
       w1_{F>0} Z⁻³[∫r²(α_-²+T−h_p)+νV_P−νG_D+2ν²L] +6R_K.

Keep the additional nonpositive (log M)_τ contributions if desired. Pressure and turning do not cancel by addition: they appear with the same nonnegative spatial weight coming from both stocks. Retain the joint viscous terms with their signs, including +2ν²L, not as two independently counted dissipative channels. The negative-alignment projection α_-² in P' is real; global strain geometry has no automatic sign from it.

The w-weighted action controls record growth because w=1 on advancing records and there dlog M/dτ=F_+ a.e. Finite upper signed prefixes of the reduced residual would suffice, not proved here. At W₃=0, K=0 and the favorable integral vanishes. Rigorously clip (K−δ)_+, do the computation on compact smooth intervals and pass δ↓0; the missed favorable contribution tends to zero locally by the bound 2K²q^(-4/3) on K≤δ. For a conditional signed-prefix criterion use uniform bounds with this same clipping of R_K.

## Thresholded form: gap attenuation retained

Let θ=βM for any fixed β>0, b=(α−θ)_+, and let Kθ and Lθ use b in place of a. Use w₂=q². Then

    (w₂F_+)_τ= w₂1_{F>0}(P'−νD')/Z³ − 2 1_{advancing records}F_+².

Here normalization loss is cancelled off records on purpose; no claim it is physical. For η>0, α_+²≤(1+η)b²+(1+η⁻¹)θ², and

    w₂ Z⁻³∫r²α_+² ≤ 6(1+η)Lθ+2(1+η⁻¹)β².

The low-alignment term is genuinely summable in the finite energy clock. Thus combine w₂F_+ with 6(1+η)Kθ, retaining the actual term (4θ/(3Z))Kθ and additional θ² and moving-threshold losses. All favorable high amplitude is discharged without assuming a local/global mismatch inequality. Clipping is handled as above. The thresholded far pressure and turning contribution to the normalized residual is bounded by CT/R³ (RECHARGE-COST29); it also is bounded in the global displayed residual since each far pressure/turn bound is O(R^-3 Z) and ∫r²=2Z. Split turning by a fixed Young coefficient, retain the near contribution, and apply the kernel tail estimate directly to pressure. What remains is high-order near pressure/turning, unfavorable α_-², and the genuinely signed derivative-gradient budget. There is no established bound on these together for arbitrary full initial data.

## Exact adverse opening of an enstrophy wave

An independent 2.5D family u=(U(y,t),0,v(x,y,t)) has pressure constant, U_t=νU_yy, v_t+Uv_x=νΔv. For periodic initial U=cos(2y), v=cos x+ε sin(x+2y), its exact volume means are P=ε, D=(17+25ε²)/2, Z=(5+5ε²)/4, L=(65+125ε²)/2. Direct differentiation gives P'=1+ε²−10νε and D'=12ε−ν(65+125ε²). Tune ν=2ε/(17+25ε²) to H=P−νD=0. Then H'=P'−νD' strictly positive, and D'=2ε(25ε²+37)/(25ε²+17)>0. For ε=1/10 the exact values are ν=4/345, D'=149/345, P'=6889/6900, H'=472957/476100. The independent SymPy check passed. The linear pressure is not an implicit driver here. Since |α|≤|v_y|/2≤ε, local −α² weakens quadratically, normalized −2F² is zero at onset, and palinstrophy already grows. Despite immediate dissipation stock growth, a short uphill wave opens. This refutes a mandatory instantaneous handover, not a delayed/cumulative one.

Use an amplitude b to realize any fixed ν (signs of the cubic/viscous balances preserved by matching ν/b). Smooth compactify the periodic vector potential with fixed-width cutoff, retune amplitude b=νD_L/P_L to exact H=0. Integrated strict signs survive for sufficiently large boxes: polynomial shell terms have O(L_side²) contributions and the full pressure Hess correction has L² norm O(L_side), giving an integrated O(L_side^(5/2)) correction against the bulk O(L_side³). Local smooth continuity yields a nonzero active interval with increasing D. No inference about indefinite recurrence follows.

Status: actual nonlinear partial absorption, exact opening obstruction and an explicit remaining signed budget. No DNS and no global regularity proof.
