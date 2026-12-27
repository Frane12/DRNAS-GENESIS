# Temporal compatibility of exact centered H^-1 covariance saturation

Status: PROVED exact signed identities, contact-tangency necessity and local strict growth when projected forcing is nonzero; OPEN uniform cumulative near-saturation cost. No new J_E/A or 3D3/4 debit.

Use raw U,Z,A, c=Z/U, K=UA/Z², r=UZ/ν⁴, d0=U²/(2ν²Z³), d_H=cd0, s=log(U0/U), χ=UY/(νZ²), π=p_e/(νc)=K+χ. For K>1, q=Sω, p_m=<L^(-1)ω,q>/U, w=q-p_mω, H=∇L^(-1)w, G=∇L^(-1)ω, G1=∇ω-cG. Define a=-νδ/(K−1), b=p_m-ac, r_q=q-bω-a Lω, R_H=∇L^(-1)r_q=H−aG1. Since a is exact projection coefficient onto G1, R_H is orthogonal to G and G1. Let E_r=||R_H||², e=d_HE_r=η−δ²/[2(K−1)]≥0. All expressions are on smooth finite-energy prefixes with K>1; K=1 degeneracy may be handled by the original uncentered law, not this singular coefficient.

## Full residual equation and contact tangency

Let L=-Δ, D_t=∂t+u·∇ and F=∇p_NS⊗ω+2νΣ_j∂j u⊗∂jω. Exact NS consequences:
D_t q=−νLq−div F, D_tω=q−νLω,
[D_t,L]ω=(Δu·∇)ω+2Σ_j (∂j u·∇)∂jω=2div(∇ω S).
Here divergence acts on rows of the tensor. Differentiate r_q=q-bω-aLω, substitute q=r_q+bω+aLω, with full time derivatives a',b'. All terms combine to
 D_t r_q+(ν+a)Lr_q+b r_q
 =−div 𝓕−(b²+b')ω−(2ab+a')Lω,
 𝓕=F+2a∇ω S−a²∇Lω.
The sign of −a²∇Lω comes from −a²L²ω in the residual evolution. This is obtained before any absolute estimate.

Write Q for orthogonal row-gradient projection in L² and Q2 for Q minus its orthogonal components along G and G1 (G,G1 orthogonal). On any time t0 at which E_r=0, we have r_q=0 in distributions. Apply ∇L^(-1) to the PDE at t0. All terms linear in r_q vanish. The two coefficient terms map into span(G,∇ω)=span(G,G1). Differentiating <R_H,G>=<R_H,G1>=0 at contact shows R_H,t is orthogonal to that span, hence exactly
 R_H,t(t0)=Q2 𝓕(t0).
Consequently E_r'(t0)=0 and E_r''(t0)=2||Q2𝓕(t0)||², provided the indicated derivatives exist on the smooth prefix. In particular exact persistence of zero gap on a nontrivial interval forces Q2𝓕=0 at every time there. If Q2𝓕(t0)≠0, E_r(t0+h)=h²||Q2𝓕(t0)||²+o(h²), strict at sufficiently small nonzero h inside the prefix. This is an actual fixed-fluid local tangency condition, not a universal bound on the magnitude of Q2𝓕 or a uniform Taylor radius as a potential singular time approaches. It does not impose a universal order of physical preokreti.

## Normalized signed law

Pair residual equation with L^(-1)r_q, use both orthogonalities, integrate material transport:
 (1/2) E_r'+bE_r+(ν+a)||r_q||²
 =<R_H S,R_H>+<R_H,𝓕>.
Since b/(νc)=π+Kδ/(K−1) and (d_H)'/d_H=−2νc−4Y/Z, one gets
 e_s+[1+3χ+K+Kδ/(K−1)]e+(1+a/ν)d0||r_q||²
 =(d0/ν)(<R_H S,R_H>+<R_H,𝓕>).
Multiplication by r³ cancels χ globally, leaving signed drift 4+K+Kδ/(K−1). It can be negative even though in scalar-adverse sector δ<−(K+4), a>0 and residual gradient coefficient 1+a/ν>0. Do not divide by e near contact or claim that a positive gradient coefficient bounds the forcing.

## Actual shared forcing and ownership

Original alpha pressure/mixed contraction uses ∇ω=G1+cG; residual contraction uses R_H⊥G,G1. Thus the same F contributes in orthogonal tensor directions after complete projection. Exact equality
 <R_H,F>=<R_H,Q2F>
preserves all signed forcing but produces no algebraic cancellation with <∇ω,F> merely by naming it shared. A joint square may only use one already-owned dissipation allocation; separately bounding F norm in both branches would not prove cumulative strict feedback. A useful exact vanishing factor is
 |<R_H,F>|≤sqrt(E_r)||Q2F||.
No known budget here bounds the normalized projected control uniformly, so near saturation alone does not force a paid cost. The higher source obeys
 <R_H,∇Lω>=<r_q,Lω>=<r_q,Lω-(A/Z)ω>,
because <r_q,ω>=0, itself following from R_H⊥G1 and G. Thus exact completion of its square against (ν+a)||r_q||² when ν+a>0 costs at most a⁴||Lω-(A/Z)ω||²/[4(ν+a)]. This is an existing higher centered spectral variance, not newly available dissipation; spending it again is prohibited. If ν+a≤0 this square allocation is unavailable.

Therefore the exact saturation condition is stronger than pointwise covariance compatibility: the orthogonally projected combined pressure, strain commutator and higher viscous forcing must vanish throughout a saturated interval. For almost-saturation the unresolved joint forcing and uniform temporal remainder remain. No proof of divergent cumulative deficit, uniform α integral or global regularity follows. GLOBAL REGULARITY — OPEN.
