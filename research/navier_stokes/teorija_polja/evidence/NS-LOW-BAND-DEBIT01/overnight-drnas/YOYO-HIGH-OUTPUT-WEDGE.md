# YOYO — high-output pressure: energy/null-structure and exact far-input wedge

Overnight proof extension; local pending consolidated commit after Frane wakes. Exact smooth unforced R³ proof, standard Fourier convention. Use Lemma C of YOYO-DELAYED-HISTORY.md (fixed lag pressure/turn, high recent c=P_high(u−d), d=heat-propagated old state, Z_d=||curl d||²/2). Known ||c||₂²≤8E0 and ||∇c||₂²≤4(Z+Z_d), ∫Z_d≤h0Z0+C_E, C_E=E0/(2ν). On hard clip the K-only coefficient multiplying an L∞ directional Hess or strain-square bound is
(χ C_K/2) dτ/dt ∫ r²a² ≤ M^-4/3 Z^1/3 .
This follows by Hölder W3^(2/3)(2Z)^(1/3), no W4/angle allocation. Existing fixed-lag b-containing pressure/turn debit remains unchanged, and all splits below concern only the surviving c×c terms.

## D. Enhanced low output via velocity-energy null structure

For divergence-free c, exact q_cc=tr(∇c²)=∂i∂j(c_i c_j). Therefore |qhat_cc(k)|≤|k|²||c||₂². For output ball Λ, Fourier inversion and directional angular integral give
||Hp_cc,≤Λ||op,∞ ≤ Λ⁵||c||₂²/(30π²).
Indeed the factor (e·k̂)² in an arbitrary unit-vector Hessian direction has angular integral 4π/3, and ∫_0^Λ ρ⁴dρ=Λ⁵/5. Similarly by Fourier Cauchy with |Ŝ|_F²=|k|²|ĉ|²/2,
||S_c,≤Λ||∞,F²≤Λ⁵||c||₂²/(20π²).
These are the energy bounds (not enstrophy-based Λ³ bounds).

Define Λ_B=Λ0(M/Z0)^(1/3), Λ_E^5=Λ0^5 (M/Z0)^(4/3)(Z/Z0)^(2/3), Λ_*=max(Λ_B,Λ_E). Keep previous proved ≤Λ_B low pressure; add only shell Λ_B<|k|≤Λ_E if nonempty, never twice. For turning take entire ≤Λ_* c-squared piece when Λ_E≥Λ_B, using its energy bound; when Λ_E<Λ_B use prior enstrophy cap. This avoids counting lower/upper squares and their cross separately. Since M^-4/3 Z^1/3 Λ_E⁵=Λ0⁵ Z/Z0², pressure enlargement has uniform cap (4E0Λ0⁵/(15π² Z0²)) C_E; turning energy choice cap (2E0Λ0⁵/(5π² Z0²)) C_E. At advancing records Λ_E grows like M^(2/5), strictly stronger asymptotic spectral reach than M^(1/3). Time derivatives of masks/projections are not part of this source-only split. Pressure high output and signed mid-upper turning cross/upper square still open, except the precise pressure wedge below.

## E. Infinite remote-input high-output pressure wedge — exact endpoint without log

At each time define a symmetric output-dependent input mask for q_cc:
|k|>Λ_* and |p|,|q|≥R(|k|), p+q=k,
R(ρ)=Λ_B (ρ/Λ_B)^(5/2).
Define q_far by restricting the exact convolution of −(k·ĉ(p))(k·ĉ(q)) to that mask, with inverse Fourier normalization. q_far is real in x because mask is invariant under p↔q and all wavevector sign reversal. For every k satisfying high-output condition, Cauchy and Plancherel, with ACTUAL spectral tails:
|qhat_far(k)|≤ |k|² ||P_{≥R(|k|)}c||₂².
For any unit e, inverse Hessian directional contraction uses (e·k̂)². Hence
||Hp_far||op,∞ ≤ (6π²)^−1 ∫_{Λ_B}^∞ ρ⁴||P_{≥Λ_B(ρ/Λ_B)^(5/2)}c||₂² dρ.
The domain is enlarged in the upper bound only, not in the ledger. By nonnegative Fubini, for each input frequency magnitude |p|≥Λ_B the radial integral extends to Λ_B(|p|/Λ_B)^(2/5), so
∫_{Λ_B}^{Λ_B(|p|/Λ_B)^(2/5)}ρ⁴dρ = (Λ_B³|p|²−Λ_B⁵)/5.
Therefore the entire infinite wedge is absolutely paid:
||Hp_far||op,∞ ≤ Λ_B³ ||∇c||₂²/(30π²)
≤ 2Λ_B³(Z+Z_d)/(15π²).
No logarithmic loss at exponent 5/2: retaining the actual tail and reversing order is essential. The weaker pointwise replacement of the tail by total D/threshold² would diverge at the endpoint. No arbitrary finite mode cutoff is used. K-weighted time cost ≤(2Λ0³/(15π² Z0))∫(Z+Z_d)dt≤(2Λ0³/(15π² Z0))(2C_E+h0Z0).
This removes genuinely all-high, unbounded output frequencies with BOTH recent high inputs sufficiently farther up the spectrum. Wedge and complement are exact disjoint Fourier kernel splits, and all prior ≤Λ_* output already accounted separately. It does NOT prove comparable-high or less-separated pressure contributions bounded; no sign inference. Below exponent 5/2 the tail-moment argument would require a power >2, not supported by this derivative clock. That is a limitation of the route, not a counterexample to Navier–Stokes.

## Physics and proof gate
The pressure Poisson structure contains TWO output derivatives rather than input derivative magnitudes. Very remote input interactions feeding a lower (even arbitrarily high) output therefore spend energy/enstrophy at the output rate, not the much larger input rates. This isolates an exact nonlocal spectral component of the YOYO delayed pressure ledger. Independently verified by NEMESIS. It does not show all recent forcing is compensated in time or that J₊ is finite universally. No new W4 or angle charge; these remain as in Lemma A. NS scaling Λ0→λΛ0, h0→λ^-2h0, M/Z0 invariant.

