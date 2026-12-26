# Fixed-threshold GEOM25 K-only record route: two actual Hessian debits

**Scope gate.** This is a genuine removal of explicitly named terms from the already existing GEOM25 K-only sufficient record route, not a purported additive removal from the HANDOVER X+6K combined right-hand side. Replacing K inside X+6K without separately proving the changed cancellation would be invalid. The K-only route does not use X; high residual remains open. Use the proof gate, not a new equivalent regularity conjecture.

Use the preceding full R³ smooth-solution notation, W_j=∫r²a^j, r=|ω|, a=α_+, M=supZ, w=(Z/M)^(4/3), K=(W3/2)^(1/3)M^(-4/3), C_K=2K/(ZW3), τ′=Z. The exact K budget is
K_τ = −C_K W4/6 − (4/3)K(log M)_τ + C_K I/2 −ν C_K D_f/6,
I=∫r²a²(|Πξ Sξ|²−ξᵀHp ξ).
The previous Hölder/Jensen proof gives C_K W4/6≥F_+² w/12. On the record set where M grows, w=1 and F_+≤2K. Denote advancing-record action J_rec=∫_{advancing record}F_+²dτ.

Use existing hard clip Kδ=max(K,δ) with **fixed δ>0** (e.g. δ=Z₀/ν³ in dimensional units, which has units of K; any fixed positive initial-data scale is allowed). Let χ=1_{K>δ}. Chain derivative χK_τ a.e. on smooth intervals, with Kδ well-defined even W3=0. Small stock on advancing records pays ≤4δ² τ_budget directly from the exact inequality F_+≤2K. No limit δ→0 required. On the active clip χ C_K dτ=χ dt/(K²M⁴)≤δ^(-2)M^(-4)dt.

## Cross-Hessian and low-low gradient piece
With G=∇ω write
D_f=6∫r²a|∇a|²+T_ll+T_rest+12(Q_l+Q_h)
where T_ll=∫[6a²S:G_lG_lᵀ−4a³|G_l|²], T_rest=∫[6a²S:(GGᵀ−G_lG_lᵀ)−4a³(|G|²−|G_l|²)];
Q_l=∫a²[(∂jω_l)_i(∂jS)_{ik}+(∂jω_h)_i(∂jS_l)_{ik}]ω_k;
Q_h=∫a²(∂jω_h)_i(∂jS_h)_{ik}ω_k.
All are exact ordered splits at fixed input Fourier cutoff Λ. Let g₀²=E₀Λ⁷/(7π²), giving ||G_l||∞,F≤g₀ and ||∇S_l||∞,F≤g₀/√2 by divergence-free Fourier symmetry. Also ||∇S||₂=√(D/2). Cauchy with W4=∫r²a⁴ gives |Q_l|≤√2 g₀ √(D W4). Young:
2ν|Q_l|≤W4/12+24ν²g₀²D.
Hence absorbing its first term consumes **only half** the real negative W4 stock loss. The second term contributes at most 24ν²g₀² δ^-2∫M^-4 D dt. Since M^-4 ≤ Z₀^-2 A_w, with A_w=M^-4/3 Z^-2/3, the previously closed weighted D clock pays it fully. No assumption on high derivatives needed for this low-containing ∂ω∂S term.

Likewise |T_ll|≤10g₀²∫|S|³≤C_GN 10g₀² Z^(3/4)D^(3/4). Its debit νχ C_K |T_ll|/6 is bounded by (5/3)ν g₀² δ^-2 C_GN Z₀^-2 C_D^(3/4)C_E^(1/4) using M^-4 Z^(3/4)D^(3/4)≤ Z₀^-2 M^-4/3 Z^(1/12)D^(3/4) and WEIGHTED-PALINSTROPHY-CLOCK.md. The low-low gradient tensor is therefore also closed.

## Retained record argument (no X double count)
Split I=I_closed+I_open by the earlier disjoint pressure/turn proofs. The K-only closed pressure/turn absolute debit χ C_K/2 is at most 1/6 of the earlier common-β absolute debit for the applicable terms; do not add them as additional expenditures in a joint identity.
Dropping the genuinely negative angle-gradient and record-normalization terms, the precise inequality is
(Kδ)_τ + χ C_K W4/12 ≤ χ C_K |I_closed|/2 + νχ C_K|T_ll|/6 +24ν²g₀² χ C_K D + Rδ_open,
Rδ_open=χ C_K[I_open/2 −ν T_rest/6 −2ν Q_h].
All explicit closed debits on the right integrate to a finite B_closed. On advancing records with K>δ the half loss on the left ≥F_+²/24. Hence
J_rec(T) ≤24[Kδ(0)−Kδ(T)+B_closed+∫Rδ_open dτ]+4δ²τ_budget.
This is an exact sufficient criterion with two genuine bounded subterms and the small-stock action paid. It does NOT prove the signed Rδ_open cap; T_rest still contains mixed/hi gradients as written, Q_h high-high, and I_open contains the true uncovered pressure/turn terms. A per-data complete cumulative bound remains open. Independently deriving the X+6K version is a separate obligation, not hidden inside this proof. No DNS, fit or extrapolation; no claim of global regularity.
