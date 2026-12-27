# DRNAS YOYO — PRESSURE–DISSIPATION CROSSOVER

2026-12-23. Exact identities versus open obligations. On the full smooth unforced finite-energy three-dimensional NS branch, use the conventions of the previous [GEOMETRIC TRANSITION CONTROL](https://github.com/Frane12/DRNAS-GENESIS/commit/0e9e8747fd7bcc7a9a80bb5080470e53df06e694). All identities hold prior to a possible loss of smoothness; smooth localized fields or appropriate decay/approximation justify integrations by parts. No extra dissipation reserve is allocated.

## Existing numerical anchor

[N128 paired time-step results](https://github.com/Frane12/DRNAS-GENESIS/commit/149448b2dc1d9577fd5888764ab2ed6e62b64445) show the following at the last accepted t=1.36: P/D=4.5496, physical B rate +0.3590566, pressure +0.4970158, mixed C −0.0113989, magnitude dissipation −0.1026241, direction dissipation −0.0239363, record derivative −0.7431790. Therefore the net signed physical rate still grows; the already real magnitude and directional losses do not yet beat pressure. Both temporal lanes stop at t=1.44 with tail_D=5.72%. This is not a crossover observation. The common N96/N128 interval only extends through 1.12. Full-field B rates are not the isolated recent HH source.

## Exact combined divergence formulation

Let L=∂t+u·∇−νΔ, A_u=∇u, B=(ω·∇)u=Sω, r=|B|, n=B/r where r>0, Q_n=I−nnᵀ, W=∫r³. The full equation is

    L B_i = f_i = −(∂i∂k p)ω_k − 2ν Σ_j (∂jω_k)(∂k∂j u_i).

All spatial indices are summed. Since div ω=div ∂jω=0,

    J_ik = J^p_ik + J^C_ik
         = (∂i p)ω_k + 2ν Σ_j (∂j u_i)(∂jω_k),
    f_i = −∂k J_ik.

This is an exact flux in physical space. With a=Jᵀn and T=Q_n J, integration by parts of r B·f yields

    W′/3 = ∫ [2r a·∇r + r² T:∇n − 2νr|∇r|² − νr³|∇n|²].

The last two terms are exactly the original magnitude and orientation losses, and sum to the same previous vector + longitudinal heat. Set A^p=J^{pT}n=(n·∇p)ω, T^p=Q_n∇p⊗ω, and their mixed counterparts a^C,T^C. Completing the existing two squares together (not separately for p and C) gives

    W′/3 = ∫ [ r|a|²/(2ν) + r|T|²/(4ν)
             − 2νr|∇r−a/(2ν)|²
             − νr³|∇n−T/(2νr)|² ].

For r=0, use the globally C² function |B|³ to define the original integral. The weighted square expressions vanish there, equivalently write r|r∇n−T/(2ν)|²; r∇n=Q_n∇B is bounded on r>0. All preceding equalities are well-defined with weighted integrands set to zero on r=0. No new heat is produced by completion of squares.

### Exact directional elimination in the joint flux

Where ω≠0, let e=ω/|ω| and Q_ω=I−eeᵀ. Then J^p Q_ω=0. Hence (a^p)⊥=0, T^p Q_ω=0 and the pressure–mixed cross terms in the positive square remainder are precisely

    r/ν (n·∇p)(n·J^C ω)
    + r/(2ν) (Q_n ∇p)·(Q_n J^C ω).

All transverse spatial columns of J^C have ZERO pressure interference, and the perpendicular derivative components of the completed squares only see mixed C. This is a true structural elimination, not a norm estimate that destroys interference. At ω=0 the pressure flux itself is zero. It does not bound the surviving parallel cross terms or the total positive flux remainder, nor does it mean pressure cannot act on the amplitude/direction through later evolution. The same normalizer and clipping are kept, with multiplier c0 M^(-3/2) W^(-2/3) applied to W′/3 exactly once and −(3/2)K_B dlogM separate.

## Exact time evolution of the signed joint rate

Use φ_ε(b)=(|b|²+ε²)^(3/2)−ε³ and W_ε=∫φ_ε(B). Write G_k=∂kB, Y=D_t B=νΔB+f, U_k=(∂ku·∇)B. For ε>0 differentiation of the joint rate retains every term:

    W_ε′ = ∫ Dφ_ε(B)·f − ν Σ_k D²φ_ε(B)[G_k,G_k],

    W_ε″ = ∫ D²φ_ε(B)[Y,f] + Dφ_ε(B)·D_t f
             − ν Σ_k {D³φ_ε(B)[Y,G_k,G_k]
                       +2 D²φ_ε(B)[∂kY−U_k,G_k]}.

The commutator is exact: D_t∂kB=∂kY−U_k. Moreover

    (D_t f)_i=−∂k(D_tJ_ik)+(∂ku_l)∂lJ_ik,
    D_t∂i p = ∂i D_t p − (∂iu·∇)p,
    D_t∂jω = ∂j(B+νΔω)−(∂ju·∇)ω,
    D_t∂ju = ∂j(νΔu−∇p)−(∂ju·∇)u.

D_tJ follows by the product rule from the displayed J. Pressure is the actual coupled pressure, not an independent time-dependent tensor: p solves −Δp=tr(A_u²). Differentiating gives D_t(-Δp)=−ΔD_tp + 2(∂ku_l)∂l∂kp +(Δu_l)∂lp, while D_t tr(A_u²)=2 tr(A_u(−A_u²−H_p+νΔA_u)). Both sides are exact. In particular deriving a dynamic ODE only in integrated pressure and heat would omit commutators and changes of shape. W_ε′→W′ on smooth branches under dominated convergence; no separate pointwise second-derivative limit at B=0 is asserted. There is no sign of W_ε″ from positivity of heat. This formula identifies the true joint derivative and the precise unbounded-by-current-clocks couplings rather than introducing a new asserted closure.

## Isotropic rotational signed storage (partial identity only)

With Ω=|ω|², d_loc=|∇ω|², LΩ=2 B·ω−2νd_loc, trace H_p=−(|S|²−Ω/2). The rotational part of the isotropic pressure source in W′/3 is J_rot=−∫r Ω B·ω/6, hence

    J_rot = −(1/24)∫r L(Ω²)
             −ν∫r(Ω d_loc/6+|∇Ω|²/12).

For S_rot=∫r Ω²/24, add its derivative to W′/3. The displayed rotational work is then replaced by
    −ν∫r(Ω d_loc/6+|∇Ω|²/12)
    +(1/24)∫Ω² Lr − (ν/12)∫∇r·∇Ω².

Use r_ε=√(|B|²+ε²)−ε and the integral/distribution chain rule if needed at zeros. This genuine stock leaves a signed source (Ω² n·f), cross-gradient and geometry terms. It is not a uniform estimate on them, or on the positive trace-strain part. No new reserve is claimed; in particular this cannot be added to previously budgeted B heat as extra debit. We document the identity rather than replace the open recent HH problem by an unsupported stock bound.

## Consequence and limits

The cumulative record-action bound is still open. One must control the surviving generically comparable recent HH source together with the existing signed heat/record terms through actual time; an instantaneous square identity or growth of either magnitude/direction heat alone does not provide that. No assumption of later dissipative dominance, no retroactive late-time stability argument. The exact geometric elimination, time derivative, and trace relation are checks on physical consistency, not a proof of global regularity.

Primary literature context: [Gibbon, vorticity alignment and pressure-Hessian evolution](https://arxiv.org/abs/chao-dyn/9709003) and [Gibbon et al., Lagrangian quaternion dynamics](https://arxiv.org/abs/nlin/0512034). The signed identities above are obtained directly from the full NS equations; the cited works are related context and are not invoked as a proof of the open cumulative inequality.
