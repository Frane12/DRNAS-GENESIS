# GENESIS — exact causal stretching-variance damping and shared alpha pressure/viscosity

27 Dec 2026. **DOKAZANO** new exact full NS variance evolution, common pressure and viscosity cancellation with the signed moving-alpha source, energy-clock damping after normalization, and precise surviving terms. **OTVORENO** actual uniform signed feedback I_b≤C+θ W (θ<1) or independent logarithmic record deficit, and global regularity. No new J_E/A, no independent ¾D3 debit, no double-counted viscosity. All smooth-prefix identities with raw U,Z,A,Y,P as before. B3 denotes ||∇Lu||₂², L=−Δ; K=UA/Z² instantaneous. c=Z/U, m=A/Z, p_e=P/Z (NOT pressure), y=Y/Z, χ=UY/(νZ²), χ+K=p_e/(νc). Pressure is p_NS, Hessian H_p=∇²p_NS. Enough Sobolev regularity on classical prefixes, no terminal smoothness assumed.

## 1. Exact material evolution and variance damping

Let q=Sω, v=q−p_eω (p_e only time dependent) and V=||v||₂²=∫|Sω|²−P²/Z. Orthogonality ⟨v,ω⟩=P−p_e Z=0. As in earlier physical alpha audit,

    D_t ω=Sω+νΔω,
    D_t S=−S²−Ω²−H_p+νΔS,
    Ωω=0.

Before estimating absolute values, the two S² terms cancel in q:

    D_t q=−H_pω+ν[(ΔS)ω+SΔω]
         =−H_pω+νΔq−2ν J,    J=Σ_j(∂_j S)(∂_jω).
    D_t v+p_e v−νΔv=−H_pω−(p_e²+p_e')ω−2ν J.

Taking the inner product with v, incompressible transport drops and the entire derivative/mean term (p_e²+p_e')ω drops exactly by orthogonality:

    V'+2p_e V+2ν||∇v||₂²=−2⟨v,H_pω⟩−4ν⟨v,J⟩.         (V)

The 2p_e V channel is a genuine dynamic damping of directional variance, not a second dissipation. On χ>1, p_e=νc(χ+K)>0. It is not necessarily positive on the whole history. The pressure and mixed gradient projections on v are actual signed quantities, not independent noises.

Let C_p=−⟨ω,H_pω⟩ and C_ν=ν∫(2Δω·Sω+ωᵀΔSω). Then the exact P' law gives

    P'=V+p_e²Z+C_p+C_ν,
    p_e'=V/Z + p_e(νm−y) +(C_p+C_ν)/Z.

No C4 or new norm bound introduced. In particular with T_α=Y'−4Y²/Z, Q_*=(Y−νA)(νA+3Y)/Z, the exact source identity is

    T_α=V−Q_*+C_p+C_ν−νA'.                                  (T)

Q_*≥0 iff χ≥K (on χ>1). The sign of the whole signed source is not inferred merely from that inequality.

## 2. Boundary-safe variance weight on the moving threshold

Use physical time here; b=b(s(t))≥1 locally AC, ḃ=2νc b_s. Set R=(χ−b)_+, ξ=R/χ on χ>b and 0 elsewhere. Define a0=U/(2ν p_e Z²) on this mask and a=a0ξ=R/(2p_eY), zero elsewhere. These quantities have positive denominators on χ>b and in a sufficiently small neighborhood of its boundary χ=b≥1 on compact nontrivial smooth prefixes. Hence a is locally AC and vanishes at every mask transition, without denominators at zero or added entrance storage. a0 alone must NOT be extended by a sharp cutoff and used as a replacement weight without accounting for moving boundaries. ξ is a locally AC positive-part map.

The actual signed integral is I_b'=R T_α/Y. The variance contribution satisfies exactly

    ∫₀ᵗ (R/Y)V = −[aV]_0^t
      +∫₀ᵗ [a'V−2ν a||∇v||²−2a⟨v,H_pω⟩−4νa⟨v,J⟩]ds_time.

All terms are zero outside the active mask with the defined convention (derivatives zero a.e. on inactive level segments). On χ>b,
     
    a0'/a0=−2ν c−4y−p_e'/p_e,
    ξ'=(b/χ) T_α/Y − (ḃ+2ν c b)/χ,
    a' V=−a(2νc+3y+νm)V−a V²/(p_e Z)
         −a V(C_p+C_ν)/(p_e Z)+a0 ξ'V.

Here the two first terms are nonpositive on the entire active mask; in particular −a V²/(p_e Z) is the true normalization effect of variance-induced growth of p_e. The last ξ' term is essential, including the actual signed output T_α and boundary ḃ; it may not be omitted even for b constant.

Before separate pressure or viscosity estimates, use actual shared vectors:

    2p_e a C_p−2a⟨v,H_pω⟩ = −2a⟨q,H_pω⟩.

For viscosity, C_ν=−2ν∑∫∂_jω·S∂_jω−4ν∑∫∂_jω·(∂_jS)ω. Expand ∇v=∇q−p_e∇ω (||∇ω||²=A) and use symmetry of ∂_jS. Exact cancellation gives

    2p_e a C_ν−4ν a⟨v,J⟩−2νa||∇v||²
      = −2ν a||∇q||² −2ν a p_e² A −4ν a⟨q,J⟩.

No positive viscous term counted twice; the original −2ν a||∇v||² is fully replaced in the last line, NOT retained as a second debit. The two displayed shared identities are the cancellation of longitudinal mean contributions before absolute estimates.

Consequently the full weighted physical identity is

    I_b(t) −∫_0^t 1_{χ>b} (a0 b V/χ)(T_α/Y) ds_time
     = −[aV]_0^t + ∫_0^t 1_{χ>b} [
         −a(2νc+3y+νm)V − a V²/(p_e Z)
         −a V(C_p+C_ν)/(p_e Z)
         −a0 V (ḃ+2νcb)/χ
         −2p_e a Q_* −2ν p_e a A'
         −2a⟨q,H_pω⟩
         −2ν a||∇q||² −2ν a p_e² A −4ν a⟨q,J⟩
       ]ds_time.                                              (J)

This is exact. The common q-pressure/viscosity terms themselves equal a (||q||²)' by the q evolution. Replacing them by the derivative raises the terminal difference [a p_e² Z], whose value on active mask is (R/2)(1+K/χ); it is not uniformly bounded from the original energy alone. Do not retain both signed forms. The extra source coefficient on the left of (J) can be large relative to R near χ=b (R→0; V need not vanish). Dividing by R or assuming a universal strict feedback coefficient is unjustified. Nor does an upper bound of that coefficient imply a strict bound for the signed integral without its time-dependent signs/transport, since I_b' may change sign repeatedly.

A concrete noncircular diagnostic is visible: on χ≥K the Q_* term is favorable; if A'≥0 and b_s+b≥0 the corresponding terms are favorable; the normalization pair is favorable if V+C_p+C_ν≥0; the q-pressure/mixed pair is favorable if ⟨q,H_pω+2ν J⟩≥0. These are checkable component conditions and not assumed for general fields. If imposed on entire excursions, they bound the **left signed combination** in (J) from its nonnegative endpoint storage and remaining negative terms. They do NOT prove a bound for I_b alone (actual source term remains), and no full mask coverage or persistent signs are claimed. This is partial signed accounting only.

## 3. Global energy-clock directional variance: exact uniform damping on χ>1

Avoid the derivative ξ' if one wants to track only the variance channel, including the full history. Use the original energy clock s=log(U0/U), now derivatives w.r.t. s. Define the smooth dimensionless normalization

    d0=U²/(2ν² Z³),  ζ=d0 V≥0.

Then d0_s/d0=−2−3χ, p_e/(νc)=χ+K. Dividing (V) by 2νc and multiplying d0 before differentiating yields

    ζ_s+(2+4χ+K)ζ+(d0/c)||∇v||² = F_V,
    F_V = d0/(νc)[−⟨v,H_pω⟩−2ν⟨v,J⟩].                 (EV)

The normalized damping coefficient is ≥7 wherever χ>1 (K≥1). The contribution of variance in the actual moving-alpha integral is precisely ∫ ξ ζ ds, 0≤ξ≤1. Therefore on the ENTIRE prefix, not summing separate excursions,

    7∫₀ˢ 1_{χ>1} ζ dσ
       ≤ ζ(0)−ζ(s)+∫₀ˢ F_V dσ
           +∫₀ˢ 1_{χ≤1} [−(2+4χ+K)]_+ ζ dσ.

This follows by retaining signed coefficient in the full EV integral and discarding the one nonnegative viscosity term only once. There is no separate recenter or entrance term, even if χ crosses 1 infinitely often. Only the extreme negative χ<−(2+K)/4 sector can give a negative normalized damping coefficient off mask. Pressure and mixed gradient forcing and this negative-χ normalization cost remain unbounded in the current argument. Thus normalized damping is a genuine causal mechanism, not universal sign or proof of a uniform bound. On a single active interval the propagator has an explicit exponential in energy time from coefficient≥7, but initial ζ and the forcing still matter.

A caution against spurious cancellation: with π=p_e/(νc)=χ+K, normalized pressure/viscous scalar C_hat=d0(C_p+C_ν), the exact p_e evolution gives

    π_s = ζ+C_hat + (π/2)(K−3χ−2).

Likewise d0 Q_*=(χ−K)(K+3χ)/2 and ν d0 A'=K_s+K(1+2χ). Substituting these into the entire alpha source (T) gives identically

    d0 T_α=χ_s+χ.

The polynomials cancel exactly; this simply recovers the original χ identity. One cannot use this replacement as an independent estimate or count ζ damping again. EV carries additional actual pressure correlation with v (orthogonal to ω), not a sign on the pressure scalar C_hat. No universal feedback coefficient follows from this scalar replacement.

**Precise remaining barrier:** prove a genuinely independent joint signed control of actual F_V, extreme negative-χ normalization, and pressure/viscosity/T_α feedback left in (J), or another valid full NS upper estimate of I_b with a strict fraction or weaker logarithmic record deficit. Neither the favorable quadratic variance nor the shared pressure algebra alone controls these terms. No proven bound here rules out full repeated nonlinear regeneration on a fixed fluid. **GLOBAL REGULARITY — OPEN.**
