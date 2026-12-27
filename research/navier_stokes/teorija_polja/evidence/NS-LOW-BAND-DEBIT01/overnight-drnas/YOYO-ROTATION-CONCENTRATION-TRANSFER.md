# YOYO: convert part of the rotational reserve into actual fourth-moment dissipation

Exact coupled K-only clipped proof refinement, independent NEMESIS derivation/audit, full unforced smooth strong NS on R³, same initial norms as prior notes. No new assumptions, no redundant simulation, no remote write. This is a genuine bound on one remaining high-pressure cross, not the global regularity result. Do not mix this ledger with the earlier X+6K route.

Notation: E,Z,D,M,A,C_E,C_D,K,δ,χ,W3,W4,C_K as in previous notes. On χ=1, C_K dτ=dt/(K² M⁴). Previous ledger YOYO-HIGH-PRESSURE-CROSS.md has remaining W4/(32 K²M⁴), rotation Rrot/(8 K²M⁴) with Rrot=∫a²r⁴, and half angle penalty, all in physical time on active clip. These are the ONLY stocks used below. Clip inactive phase never spends these stocks.

## T. Exact physical fourth-moment transfer, including inactivity

Let V=∫r⁴, f=r², d_f=||∇f||₂², X=d_f/√V, Y_dir=∫r⁴|∇ξ|²/√V, L=κ M^-β √V with β=55/24 and data-fixed κ>0 chosen below. Nonzero strong solution has V>0 wherever Z>0; zero field trivial, continuous limits at any terminal zero. No memory reset or differentiation of Fourier mask.

Full vorticity equation, incompressible transport and diffusion integration give
V′=4∫α r⁴−4ν∫r²|∇ω|²−8ν∫r²|∇r|²
  =4∫α r⁴−3ν d_f−4ν∫r⁴|∇ξ|².
Thus
L′ ≤2κ M^-β V^-1/2∫a r⁴ −(3κν/2) M^-β X−2κν M^-β Y_dir,
with omitted normalization term −β(M′/M)L≤0.

ACTIVE K>δ: Cauchy ∫a r⁴≤√(Rrot V), and exact Young
2κ M^-β √Rrot ≤ Rrot/(16 K²M⁴)+16κ² K² M^(4−2β).
By prior Jensen W4≥2K⁴ M^(16/3) Z^-1/3≥2K⁴ M⁵. Choose κ²≤Z0^(2β−3)/512 (β≥3/2). Then 16κ² K² M^(4−2β)≤ W4/(64 K²M⁴). This is an explicit transfer of HALF remaining rotation and HALF remaining W4 into the physical concentration dynamics, leaving Rrot/(16 K²M⁴), W4/(64 K²M⁴), the latter still gives j_rec/128 by previous record coercivity. The original half-angle loss is untouched. No additional unproved positive term.

INACTIVE K≤δ: rotation and W4 stock are not available. Need real independent energy-clock cap, not a phase reset. Hölder gives
∫a r⁴≤W3^(1/3)(∫r⁵)^(2/3)≤C W3^(1/3) V^(7/12) d_f^(1/4),
by GN for f=r² in L^(5/2): interpolation between L² and L⁶ with exponent 3/10, Sobolev L⁶≤C||∇f||₂. The positive L′ term is ≤ C κ M^-β W3^(1/3) V^(5/24) X^(1/4); Young spends at most (κν/2) M^-β X and leaves C κν^-1/3 M^-β W3^(4/9)V^(5/18).

Now use BOTH exact K inactivity bound W3^(4/9)≤C δ^(4/3) M^(16/9) and classical W3≤||ω||6² ||S||_(9/2)³≤C Z^(1/4) D^(9/4), so W3^(4/9)≤C Z^(1/9)D. Interpolate these by exponent θ=3/32 on the latter, and V^(5/18)≤C Z^(5/36) D^(5/12) by GN on ω. This leaves
C κν^-1/3 δ^(29/24) M^(29/18−β) Z^(43/288) D^(49/96)
= C κν^-1/3 δ^(29/24) (AD)^(49/96) Z^(47/96)
at β=55/24. Time Hölder pays it by C κν^-1/3 δ^(29/24) C_D^(49/96) C_E^(47/96), across all inactive intervals. In particular switching, however frequent, costs no reset or endpoint debit. Directional sink Y_dir is untouched.

Thus the joined stock Kδ+L acquires real additional physical sink ≥κν M^-β X throughout and full 2κν M^-β Y_dir, while retaining the specified original rotation/W4/angular sinks and existing residuals. This is a RELATIVE budget within that joined stock, not an absolute bound on ∫X while original residual is open. Nash ∥f∥₂≤C(2Z)^(2/5)||∇f||₂^(3/5) yields X≥c V^(7/6)Z^(-4/3). The sink is a physical concentration-gradient loss, not an artificial memory term.

## U. Close actual remaining high-pressure longitudinal-amplitude × historical-strain² cross

In the still-open pressure cross (χ C_K/2)∫a²(ω×ℓ_c)·∇p_R, use exact adaptive gradient reference b_g,c_g and ℓ_c=Δc_g=−curlω_c. Decompose each G_c column parallel/perp to FULL ξ:
g_parallel=G_cᵀξ=∇r−G_bᵀξ, ℓ_{c,parallel}=−g_parallel×ξ.
Then ω×ℓ_{c,parallel}=−(1/2)Π⊥∇f+r Π⊥G_bᵀξ. This is an exact decomposition of the surviving c factor, not another subtraction of the already paid ℓ_b term.

For a² use fixed bounded-strain reference S_B and recent S_C from pressure/turn, α_B=ξᵀS_Bξ, α_C=ξᵀS_Cξ, and a²=1_{α>0}(α_B²+2α_Bα_C+α_C²). Isolate only historical-strain² coefficient α_B² in longitudinal c cross. The full α>0 mask is kept, not separate positive parts. Known ||S_B||∞≤B0, and adaptive ||G_b||∞≤g_b≤C M/Z0.

For −(1/2)Π∇f piece, clipped physical-time bound is
(δ^-2 B0²/4) M^-4 √d_f ||∇p_R||₂
= C M^-4 V^(1/4) √X ||∇p_R||₂.
Young spends at most (κν/2) M^-β X and leaves
C/(κν) δ^-4 B0⁴ M^(-8+β)√V ||∇p_R||₂²
= C/(κ²ν) δ^-4 B0⁴ M^(-8+2β) L ||∇p_R||₂² = g(t)L.
At β=55/24, exponent −8+2β=−41/12<−2, so ∫g finite by the earlier exact ∫M^-2||∇p_R||² clock and M≥Z0. No bound on current L assumed; use joined-stock integrating factor below. For second correction rΠG_bᵀξ piece, absolute bound ≤Cδ^-2 B0² M^-4 g_b√(2Z)||∇p_R||₂≤C M^-3√Z||∇p_R||₂ integrable by Cauchy using ∫M^-2||∇p_R||² and ∫M^-4Z. This pays both pieces of the actual α_B² longitudinal c cross without double count, and with no spatial mask boundary.

Retained joined stock Y=Kδ+L≥L. Thus Y′ + c record_j + retained sinks ≤ closed_integrable_debits + R_open + gY, with c=1/128, and nonnegative g with finite integral. Multiply exp(−∫g), bounded above by 1 and below by e^−∫g>0. If later one proves an upper bound on the unweighted signed prefix A_R(t)=∫R_open dt, the weighted prefix remains bounded by the same nonnegative upper bound, since ∫wR_open=w(T)A_R(T)+∫g w A_R and weights sum to 1. No need to assume absolute integrability of signed residual, or bounded Y. This is genuine equation-level elimination of one additional high-pressure subterm conditional only on the already proved clocks, with the remaining signed residual explicit.

Remaining W4/(64K²M⁴), Rrot/(16K²M⁴), half original angle loss, ≥κν/2 M^-β X and 2κν M^-β Y_dir (with integrating factor). Open pressure longitudinal mixed/high strain terms and directional cross, reflection-gradient term, pure recent strain square, turning and both recent high-viscous tensors. No claim these are jointly dominated. The tempting generic pure-pressure GN route does not close even for full pressure: optimistic estimate M^-4/3 V^5/12 X^.5≤C M^-4/3 X^(6/7) Z^(10/21) would need β≤7/6 even at record frontier to pay by M^-β X and energy; incompatible with active β≥3/2 and all-phase β=55/24. Moreover arbitrary masked pressure is not an ordinary spatial Riesz Lp operator. We do not promote that estimate to a bound on the actual residual. Direct scalar costs alone still allow arbitrarily large records; see shell recurrence proof.

## U refinement — replace longitudinal-only debit by the entire historical-strain² recent cross

The new directional sink permits a stronger statement without another physical-space mask. Replace U's longitudinal-only treatment (do not add it again) as follows. Keep the same exact a²=1_{α>0}(α_B²+2α_Bα_C+α_C²) coefficient split; take the entire α_B² term in the remaining pressure cross, with ℓ_c=−curlω_c. Pointwise |ℓ_c|≤√2|G_c|≤√2(|G|+|G_b|), and precisely
∫r²|G|²=d_f/4+∫r⁴|∇ξ|²=√V(X/4+Y_dir).
Therefore the absolute K-weighted α_B² term is bounded by
C δ^-2 B0² M^-4 V^(1/4) √(X+Y_dir)||∇p_R||₂ + C δ^-2 B0² M^-4 g_b√Z ||∇p_R||₂.
The second term is integrable as in U. Spend only (κν/2)M^-β(X+Y_dir) by Young on the first term; the exact same integrable coefficient g(t)L from U pays the remainder. The combined Kδ+L Grönwall and monotone-weight signed-prefix argument is unchanged. This now genuinely closes **both** amplitude and direction components of the recent high Δu pressure cross with historical strain squared. No separate longitudinal contribution/correction needs to be charged again. The new physical sink remains ≥κν/2 M^-β X+(3κν/2)M^-β Y_dir, while W4/(64K²M⁴), Rrot/(16K²M⁴) and half original angle loss remain. Only the mixed/high strain coefficient 2α_Bα_C+α_C² on that cross stays open. Other pressure, deformation and recent gradient terms remain as above. This is a strictly stronger closure than U, not a second budget.

## V. The same physical sink closes historical-strain² in the all-recent gradient tensor, plus the pure historical strain triple in T_c

Another independently checked exact elimination (no arbitrary masks). In surviving recent-gradient Q_c=∫a²(∂jω_c)_i(∂jS_c)_ik ω_k (here c is adaptive gradient reference), expand a² under the full α>0 mask with fixed-lag bounded S_B as in U. Isolate historical coefficient α_B² only. Then
|Q_{c,B²}|≤B0² ||r G_c||₂ ||∇S_c||₂
≤C B0² [V^(1/4)√(X+Y_dir)+g_b√Z]√(D+D_v,g),
where v,g is adaptive gradient reference and ||G_c||₂≤√D+√D_v,g. The original factor 2νχ C_K dtau≤2νδ^-2 M^-4 dt, with its sign safely bounded. First product Young spends at most (κν/4) M^-β (X+Y_dir) and leaves g_Q(t)L with g_Q=C M^(-8+2β)(D+D_v,g) (data/ν/κ constants). The normalized adaptive reference clock ∫M^-2D_v,g is finite by prior D_v≤C/(νh)[Z(t−h)+h^-1∫_s^t Z], since M^-2/h and M^-2/h² bounded, increasing shift, fixed h0 window Fubini, and initial early terms. Thus ∫g_Q finite, as −8+2β=−41/12<−2. Second product is ≤C M^-3√Z√(D+D_v,g), integrable by Cauchy. Reduce U's previous Young allocation to κν/4 (only changes finite g constant). Combined U+V allocate ≤κν/2 times (X+Y_dir) total; previously promised remaining sinks unchanged. Use g+g_Q in the same joined-stock integrating factor. This is a separate original Q_c tensor term, not counted in the pressure cross.

For the other surviving T_c=∫[6a²S:G_cG_cᵀ−4a³|G_c|²], expand full S=S_B+S_C, a² and a³ under full α>0 mask; pure historical terms 6α_B² S_B:G_cG_cᵀ−4α_B³|G_c|² satisfy absolute total bound 10 B0³||G_c||₂² and are paid directly through χ C_K dtau≤δ^-2 M^-4 dt and ∫M^-4(D+D_v,g) finite. These are newly isolated pure historical strain coefficients of the both-recent-gradient tensor; older b-gradient tensor pieces are not repeated. The mixed and pure S_C coefficients remain explicit and open. No new sink spent on T_c.

Final signed residual is smaller than U: both complete α_B² pressure cross and α_B² Q_c are paid (one integrable Grönwall rate, two exact source debits); pure historical T_c strain cube paid. The full joined stock and remaining rotation/W4/magnitude/direction/angle sinks are unchanged from U refinement. No claim that this completes the generic recent high-pressure or recent strain dynamics.
