# One joint pressure–strain square equation and its causal record ledger
24 Dec 2026. **Exact whole-space/periodic smooth-prefix identities**, no new assumptions. Companion PRESSURE-CONTRACTION-COUPLED-RECORD.md. Conserve prior closed sectors and do not spend a physical negative term twice.

## 1. Where the pressure variance goes (and what is not energy)
Using F₀=(1/2)||B⁰||², B⁰=K⁰+(S²)⁰=K+S²−gI/6, C=∫K:S², Q_p=(1/2)||K⁰||² and V₄=∫g², the exact identity is
```
F₀′ = (3/2)Q_p′ + C′ + (1/2)(||S²||₂²)′ − V₄′/24.
```
Pressure variance is a tensor norm, **not conserved kinetic energy**. In the first two derivatives the signed contraction T=∫S:K² has coefficients +2T and −2T respectively. The negative T part of Q_p′ is exactly compensated by the opposite mixed correlation C′; this is a genuine internal algebraic exchange, NOT an additional budget of fluid energy. Other pressure, strain and rotation sources remain. The residual F₀ growth may come from the strain fourth moment rather than from pressure variance. On a whole interval no endpoint is dropped.

The physical strain fourth power obeys
```
(1/2)(||S²||₂²)′ = −2∫tr S⁵ −2∫S³:Ω² −2∫S³:K +2ν∫S³:ΔS.
```
The last term, integrated over the full domain, is exactly
```
−2ν Σ_l∫ [ ||S ∂_l S||_F² + (1/2)||S ∂_l S+(∂_l S)S||_F² ].
```
Proof: differentiating S³, the contraction with ∂S is 2tr[S²(∂S)²]+tr[S(∂S)S(∂S)], equal to the displayed sum. The vorticity trace subtraction −V₄′/24 contains opposite signed viscous terms; **do not use the fourth-moment viscosity separately as a free reserve**. It must accompany V₄′ or be replaced by the one joint heat equation below.

## 2. Derive a single joint heat equation before pairing
Write G=∇u, Ω=skew G, K=∇²p, q=tr G²=−Δp, ℒ=(∇²−IΔ/3)(−Δ)⁻¹, K⁰=ℒ q, A⁰=(S²)⁰. Use the complete incompressible NS equations:
```
(D_t−νΔ)q=−2tr G³−2S:K−2ν Σ_l tr[(∂_l G)²],
D_t S=−S²−Ω²−K+νΔS,
(D_t−νΔ)A⁰ = −{S,S²+Ω²+K}⁰ −2ν Σ_l ((∂_l S)²)⁰,
(D_t−νΔ)K⁰ = ℒ[−2tr G³−2S:K−2ν Σ_l tr[(∂_l G)²]]
                  +[u·∇,ℒ]q.
```
Here {X,Y}=XY+YX. The last transport commutator is exact; its pairing against K⁰ alone vanishes, but its pairing against A⁰ need not. Adding gives
```
(D_t−νΔ)B⁰ = N_B + M_B
N_B = ℒ[−2tr G³−2S:K]+[u·∇,ℒ]q−{S,S²+Ω²+K}⁰
M_B = −2ν [ℒ Σ_l tr[(∂_l G)²] + Σ_l ((∂_l S)²)⁰].
```
No closure approximation. The **one gradient** is ∇B⁰=∇K⁰+∇(S²)⁰, not two separately selectable dissipations. Its cross term can have either sign. Now pointwise
```
(D_t−νΔ)|B⁰|²/2 + ν|∇B⁰|² = B⁰:(N_B+M_B).
```
So on any complete interval [a,b] of actual smooth evolution,
```
F₀(b)−F₀(a)+ν∫_a^b ||∇B⁰||₂² dt
  = ∫_a^b ⟨B⁰,N_B+M_B⟩ dt.
```
This includes both recharge and depletion without resets, and telescopes across any number of consecutive intervals. Do not infer the right-hand side has a universal sign. The trace-free normalization here is algebraic elimination of a tensor trace, not record normalizing the amplitude.

## 3. Exact whole-history record accounting with one joint heat term
Use the actual advancing record measure dμ=dL/(2M²), backward record weight w_t(s)=(M(s)^(-2)−M(t)^(-2))/4 and primitive W_t(s)=∫_s^t w_t(r)dr. The old production ledger and exact pressure square give
```
J_r+∫D dμ = w_t(0)P(0)
    +∫ w_t[||Sω||₂² −||q||₂²−V₄/12−2νT1+4F₀]ds.
```
Use ∫w_t F₀=W_t(0)F₀(0)+∫W_t F₀′. With the joint heat equation there is now the **single exact causal pressure–strain replacement ledger**:
```
J_r+∫D dμ+4ν∫ W_t ||∇B⁰||₂²
 = w_t(0)P(0)+4W_t(0)F₀(0)
   +∫ w_t[||Sω||₂²−||q||₂²−V₄/12−2νT1]
   +4∫ W_t ⟨B⁰,N_B+M_B⟩.
```
All time integrals are from 0 to t on the same trajectory. Negative signs retained. The initial storage term is bounded on any fixed finite time interval since W_t(0)≤t/(4Z₀²). This identity replaces the original whole pressure term and its causal representation; it is not an extra payment on top of it. In particular do not count −||q||², −V₄/12, pressure variance contraction, strain-fourth diffusion or K⁰ diffusion again as available independent budgets. The actual kinetic energy clock remains exactly ν∫Z≤E₀. Complete YOYO cycles and arbitrary overlapping reactivations are included by the single whole-history identity. No monotonicity of either physical store or individual scale required.

The earlier record-cost contradiction c_n ΔJ_r,n≥ν(log2)²/4 still needs an O(1+L²) upper bound for the actual combined right-hand side. That has NOT been shown. In particular the mixed viscosity M_B and nonlinear joint source are not assumed absorbable. No new open lemma replaces the original generic-source obligation; this is a derived exact signed physical budget with a genuine single nonnegative gradient sink, not the missing estimate.
