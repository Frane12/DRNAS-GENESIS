# DRNAS — srednji sektor: udaljeni križni primatelji
31.12.2026. **GLOBAL REGULARITY — OPEN.** Sole focus: close the existing signed middle-window work, not a new functional or reserve. Follow-up to [DONOR-RECEIVER](COMMON_DONOR_RECEIVER_MOVING_WINDOW_SIGNED_LEDGER.md) and [RECORD-CLOCK](FIRST_PASSAGE_RECORD_NORMALIZED_WINDOW_CLOCK.md). This estimates a previously retained low–far-high receiver subset using only the already present negative curvature; the active cumulative remainder is still open. Protected ¾D₃ untouched.

## 1. Exactly the existing window
On the same smooth, unforced R³ NS prefix, write E=||u||₂²/2, Z=||ω||₂²/2, n=ω/√(2Z), X=||Δn||₂, d=Δn+λn, λ=||∇n||₂², μ=σ+νλ. Use the existing instantaneous masks and coefficients S_mid and T=S_mid²−H_mid (H_mid is the exact previously retained masked pressure Hessian, NOT a new pressure of the mid field). On the active set J_R, μ>h₀Z. The existing upper numerator is
    R_window = W_T(n;L,N)−σ_mid²−2ν C_window−ν²X²/8−ν²||d||².
The low-low block is already energy-paid; high-touching >N is already curvature-paid. Neither is used again.

Let H≥8L, l=P_<L n, h=P_{H<|ξ|≤N} n (zero if H≥N). The previously retained cross term is
    Q_far = 2〈l,T h〉−4ν C_mid(l,h),                     (1)
where C_mid(l,h)=Σ_(i,j,k) ∫ (S_mid)_{ij} (∂_i l_k)(∂_j h_k), namely the symmetric polarization of the original gradient quadratic form C_mid. The tensor T and this form are real symmetric. This is precisely a disjoint subset of the original window, including both orders, not the entire high receiver contribution. Define A_L=||l||∞, B_L=||∇l||∞ (component conventions absorbed by universal constants), and X_{≥r}=||ΔP_{≥r} n||₂.

## 2. Output L² bound couples the SAME donors to the far receiver
Use disjoint dyadic shells [q,2q), q powers of two. For a shell at q, any donor pair contributing to output |ξ|≥q has maximal shell edge m≥q/4. Order actual donor pairs by that edge, counting the same-shell diagonal once. For T's S_mid² term group all smaller donors per m; for H_mid group the precise still-retained smaller-donor union per q,m and order, as in the previous pressure proof. Partial shell masks do not change the estimates. Each grouped product has Fourier L∞ bounded by C||∇U_m||₂√Z (Fourier Cauchy–Schwarz); the pressure gradient-product Hessian multiplier has bounded order-zero symbol. An output shell has Fourier volume O(q³), so
    ||P_q T||₂ ≤ C q^(3/2) √Z Σ_{m≥q/4} ||∇U_m||₂.
The same actual high donor is recovered from full normalized vorticity:
    ||∇U_m||₂ ≤ C√Z m^(-2) X_m,   X_m=||ΔP_m n||₂.
Geometric Cauchy–Schwarz over m now gives
    ||P_q T||₂ ≤ C Z q^(-1/2) X_{≥q/4}.                (2)
No signed assumption on the pressure or strain; all mask-dependent grouping is retained. The bound is uniform in the number of donor shells and in the moving cutoff M. Likewise
    ||P_q S_mid||₂ ≤ C√Z q^(-2) X_q.                    (3)
For partial shell edges only the corresponding projection is smaller. These inequalities are on the instantaneous field, so do not differentiate moving boundaries.

## 3. Far cross pairs can be absorbed at a smaller cutoff than the whole-window cutoff
In (1), Fourier support forces each coefficient q comparable to the high receiver frequency r>H; because |ξ_l|<L≤H/8, one may take q≥H/4 and the high receiver's frequency in [q/2,4q], intersected with its exact mask (enlarging this finite interval by a fixed factor would only change C). All donors in (2) then have edge m≥H/16. Let X_*=X_{≥H/32}. Put h_q=P_{[q/2,4q]}h so
    ||h_q||₂ ≤ C q^(-2) X_{h,q},  ||∇h_q||₂ ≤ C q^(-1) X_{h,q},
where X_{h,q}=||Δ h_q||₂ and bounded shell overlap gives Σ_q X_{h,q}²≤C X_*². By Hölder and (2),
    |2〈l,T h〉| ≤ C A_L Z Σ_{q≥H/4} q^(-5/2) X_{≥q/4} X_{h,q}
                  ≤ C A_L Z H^(-5/2) X_*².              (4)
The last step uses X_{≥q/4}≤X_* and a geometric Cauchy–Schwarz sum. By (3),
    |4ν C_mid(l,h)| ≤ Cν B_L√Z Σ_{q≥H/4} q^(-3) X_q X_{h,q}
                      ≤ Cν B_L√Z H^(-3) X_*².           (5)
Thus the entire signed pair-block admits an upper absorption:
    Q_far ≤ C[Z A_L H^(-5/2)+ν√Z B_L H^(-3)] X_*².
Choose ε=1/16 and
    H=max{8L, (C Z A_L/(ε ν²))^(2/5),
                  (C√Z B_L/(ε ν))^(1/3)}               (6)
with the constant large enough to apportion ε/2 to each estimate. If the threshold is ≥N the block is empty. The old 1/8 curvature remains at low frequencies and at least 1/16 at high frequencies: subtract ε only from the actual tail X_*². The entire d-square, full radial subtraction σ_mid², and all other signed contributions remain.

For a fully explicit scale choice use A_L≤C L^(3/2), B_L≤C L^(5/2) since ||n||₂=1. In the late regime μ comparable to Z, with fixed ν and the previous thresholds, L is of order Z^(1/3) (fixed dimensional reference factors understood). The two new scales in (6) are then O(Z^(3/5)) and O(Z^(4/9)), respectively; H=O(Z^(3/5)), compared with the permitted whole-window N of order Z. This is a genuine removal of the *very low ↔ far high receiver* block in this regime. It is not removal of all receivers above H. For μ much larger than Z, (6) is the actual adaptive threshold; no universal Z^(3/5) claim.

## 4. Same target, smaller remainder
Define the exact pair-restricted upper numerator
    R_focus=(W_T−2〈l,T h〉)−σ_mid²
             −2ν(C_window−2C_mid(l,h))
             −ν²X²/8 + ε ν²X_*² −ν²||d||².
Then R_window≤R_focus pointwise, and
    W_R=∫_{J_R} R_window/μ ≤ ∫_{J_R} R_focus/μ.
This is substitution of a proven upper estimate, not a second payment. The new numerator retains all middle–middle interactions (even when one is very high), the near-cross pairs, full signed pressure, and whole radial and d terms. The completed active components must still be booked using the EXACT R_exact, not an upper estimate. The only required global target remains the active-component upper estimate, or the sufficient full-clock inequality
    ∫_{J_R} R_focus/μ ≤ 3ρ/2 + log[(2+ρ)log(2+ρ)] + C_data
on the divergent-weight first-front set. That inequality is **OPEN**. No pointwise sign, recurrence limit, numerical proof, fresh reserve or global regularity claim. This narrows the interacting middle sector without altering the physical ledger. ¾D₃ netaknuto.
