# Exact transfer of negative C storage into original I_b

Status: PROVED signed identities and scalar selectors, OPEN universal cumulative bound. No new J_E/A, no D3 allocation. All notation from EXACT_NEGATIVE_C_COUPLED_STORAGE_AND_SIGNED_REACTION_OPTIMIZATION.md.

Let b_th(s)≥1 be an AC activation threshold; ξ=(1−b_th/χ)_+ on χ>b_th and zero otherwise, y=(-x)_+, x=C/(νZ), π=K+χ. I_b,s=ξχ²(α−2)=ξχ_s+(χ−b_th)_+. Define D=∇v, G1=∇ω−cG, J1=d_H<F,G>, J2=2d_H<GS,H>, J=J1+J2, S0=(d0/ν)(<H,F>+<HS,H>), B_G1=d0<G1,F−2νD>. Direct exact α ledger:
 I_b,s=ξ[ζ+B_G1+J1−K_s−K(1+2χ)−(3χ²+K²)/2].
This uses Q_*+2νp_eA=(3Y²+ν²A²)/Z and −νd0A'=−K_s−K(1+2χ), before any separate absolute estimate.

Substituting J1=x_s+χx−η+x²/2+π−J2 yields the all-history formula
 I_b,s=ξ[ζ−η+x_s−K_s+χx+x²/2+χ−2χK−(3χ²+K²)/2+B_G1−J2].
Here x_s=(x_+)_s−y_s globally a.e.; keep K_s globally rather than dropping it at C=0 transitions. Both x_+,y vanish at their interfaces, no endpoint jump from these factors. On x<0,
 I_b,s=ξ[ζ−η−(y+K)_s−χy+y²/2+χ−2χK−(3χ²+K²)/2+B_G1−J2].
Integrating the derivative terms by parts produces ξ_s(y+K), with the original exact activation law ξ_s=b_th(α−2)−(b_th+b_th,s)/χ on active mask. The returned factor relative to I_b,s is b_th(y+K)/(ξχ²), possibly singular near activation. It cannot be declared a uniform θ<1. No sign assumed for x_s, y_s, K_s, α−2.

Exact covariance on χ≥1 gives η≥2(y+1+χ), hence y²/2−η−χy≤y²/2−(χ+2)y−2(1+χ). The latter is nonpositive when y≤χ+2+√(χ²+8χ+8); at χ=1 this extends to 3+√17, strictly beyond y=6. Exact sharper condition y²/2≤χy+(π+y)²/[2(K−1)] covers all 1<K≤2 for χ≥1 and additional states. Also if K≥y the whole scalar block y²/2−η−χy+χ−2χK−(3χ²+K²)/2 is favorable. These are actual scalar sign improvements, but the B_G1 and other forcing remain.

## Whole-history weighted B_a transfer, with mask and boundary terms

Fix a>0 constant. On y>0 set Q=η+a y²/2, T=Q/(a y), γ=Q/(a y²)=1/2+η/(a y²). Then B_a=r²Q and
 Q_s+2(χ−1)Q+R_a=S0−a y(J1+J2).
Choose a smooth scalar θ(y)∈[0,1] with θ=0 for y≤5, θ=1 for y≥6. This is only an ownership taper, not exclusion of the complementary source. All products involving θ/y and θT extend smoothly by zero for y≤5. Define γ_θ=θγ−θ_y T, also zero there. Multiply B_a law by λ=ξθ/(a y r²). The exact derivative λ_s B_a in the Q equation contains all three contributions ξ_s θT, −ξγ_θ y_s, and −2(χ−1)ξθT (the latter moved to left). Use y_s=−χy−η+y²/2+π−J1−J2 only where the taper is nonzero. Add the original α ledger and retain the complement (1−θ)J1 before substituting this y_s.

Define nonnegative storage S=ξ(K+θT) and signed reaction
 R_joint=ξ[ θ R_a/(a y)+2(χ−1)θT−γ_θ(χy+η−y²/2−π)
             +K(1+2χ)+(3χ²+K²)/2 ].
Then the exact total signed source is
 F_joint=ξ[ζ+B_G1+θ S0/(a y)+(1−θ+γ_θ)J1+(γ_θ−θ)J2]
            +ξ_s(K+θT).
The global identity is
 I_b,s+S_s+R_joint=F_joint.
All θ quotients mean their continuous zero extension below y=5; no singular division at y=0. In particular θ=0 recovers the original α ledger with K_s integrated into ξK. All moving activation costs are retained. θ is AC through repeated crossings; no independent endpoint reset. On χ=b_th the activation ξ=0 and the actual storage vanishes; its derivative is understood a.e. In transition 5<y<6 the θ_y T contribution is essential, with no presumed sign. Full identity holds on every smooth prefix.

For θ=1 (y≥6), pressure aligned with G initially had coefficient 1; after the exact storage derivative it has coefficient γ, while J2 coefficient becomes γ−1. For a=2 and actual R2<0 the exact necessary η/y²<(y−2)/(y+3) implies
 γ=1/2+η/(2y²)<1−5/[2(y+3)].
This is strict reduction of one signed scalar forcing coefficient, not a bound for the full source: J1 itself can have either sign, B_G1 and residual H source remain, and activation feedback ξ_s(K+T) is not paid. For nonconstant a, λ_s also has −a_s/a and B_a source has +a_s y²/2; their net storage transfer is exact, not a free gain. A discontinuous selector would require explicit jumps.

## Why the scalar margin is not a proven record deficit

The direct mean estimate is stronger than using Gram alone: C=−<G,u⊗ω> and ||G||₆≤C√Z, ||u||₃≤C(UZ)^(1/4), ||ω||₂=√Z imply |x|≤C_x r^(1/4) globally, independent of K. Thus y≤C_x r^(1/4) and 1−γ>c/(1+r^(1/4)) even without bounded K. Along product record L_B=log(r_record/r0) this guaranteed margin decays exponentially and its integral in L_B converges. A divergent record deficit cannot be inferred. Nor can a signed coefficient reduction for J1 alone be multiplied by an unproven positive source clock. This is why the actual weighted forcing time law remains necessary.

## Delayed storage diagnostic and exact cumulative accounting

For any two times s0,s1, the common ledger gives
 I_b(s1)−I_b(s0)+S(s1)−S(s0)+∫[R_joint−F_joint] ds=0.
Track actual ∫R_joint and ∫F_joint jointly and their spread, rather than counting a favorable R2 while neglecting transfer derivatives. The original signed activation identity I_b=G_b−G_b(0)+V_b+∫b_th,s log_+(χ/b_th)ds implies, with W=G_b+V_b,
 W(s)+S(s)+∫₀ˢ[R_joint−F_joint]dσ
 =G_b(0)+S(0)−∫₀ˢ b_th,σ log_+(χ/b_th)dσ.
This is a fixed-history exact accounting including incomplete and repeated episodes. NEMESIS can track cumulative R_joint−F_joint, both storages and their residual equality. It is not a proof of a uniform bound; original I_b control would follow only from an independently established upper bound on the actual accumulated signed expense F_joint−R_joint (and moving threshold cost). The activation return relative to I_b,s is b_th(K+θT)/(ξχ²), potentially unbounded at activation. Hence no fixed feedback coefficient is obtained for I_b. No direct comparison with prior L−I_rem record deficit can be claimed without an existing proved transfer between the two ledgers. GLOBAL REGULARITY — OPEN.
