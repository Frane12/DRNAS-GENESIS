# DRNAS — srednja jezgra: potpisana poluga naspram već plaćene toplinske obnove
31.12.2026. **GLOBAL REGULARITY — OPEN.** Direct attempt to close the sole signed fresh work of [MID-RENEWAL](MIDDLE_CORE_CAUSAL_THERMAL_RENEWAL_LEDGER.md), using [MID-HEAT-GRAM](MIDDLE_CORE_HEAT_GRAM_HARMONIC_RENEWAL_PRICE.md) and [MID-ASCENT](MIDDLE_CORE_LAST_ASCENT_THERMAL_INNOVATION_PRICE.md). New exact all-time overlap bound and signed necessary divergence. The resulting leverage criterion is not yet proved from the actual NS dynamics; the uniform magnitude estimate is too weak. No new spatial cutoff, no further reserve. Protected ¾D₃ untouched.

## 1. No double-counting even over continuous overlapping renewal times
Use the actual f(t), P_mid(t), F=−Π div(u⊗u) and causal interval [s(t),t] from MID-RENEWAL. For an admitted ξ, k=|ξ|, ℓ=t−s>0,
    g(t,ξ)=widehat(Λf(t))(ξ)=∫_s^t a(v) Fhat(v,ξ)dv,
    a(v)=k exp(−νk²(t−v)), D(k,t)=∫_s^t a²=(1−e^(−2νk²ℓ))/(2ν).
Use Cauchy–Schwarz with NONNEGATIVE weight a, not the unweighted time interval:
    |g|² ≤ (∫_s^t a)(∫_s^t a |Fhat|²).
Since (∫a)/D=2/[k(1+e^(−νk²ℓ))]≤2/k,
    |g(t,ξ)|²/D(k,t) ≤ 2∫_s^t e^(−νk²(t−v)) |Fhat(v,ξ)|² dv.  (1)
Omit inadmissible modes and zero-length windows. Unlike the endpoint inequality in MID-HEAT-GRAM, (1) retains a decaying filter in the cost itself. Define the thermal-rate version of the SAME heat-aligned squared norm:
    Q(t)=∫_(mid(t)) ν k² k^(−3) |g(t,ξ)|²/D(k,t) dξ.
This is a reweighting by each mode's own heat rate, not an energetic reserve. Multiplying (1) by ν k² k^(−3), using Tonelli and dropping the interval/mask indicators ONLY in this nonnegative estimate, gives
    ∫_a^t Q(v)dv ≤ 2∫_a^t ||Λ^(−3/2)F||₂² dv
                ≤ C E(a)²/ν.                          (2)
Indeed for each fixed source time r and k, ∫_r^t νk² exp(−νk²(v−r))dv≤1. This works over ALL times, including off-front active returns, with overlapping moving ancestor intervals and no separation assumption. The tail of Q is absolutely integrable on a finite maximal interval. The bound is the same ordinary-energy source action, not an additional price to sum with the earlier Gram estimates.

## 2. A signed necessary divergent cost on a putative singular history
Retain the original record-normalized clock (not its positive-part integrand). Put ρ=log(Z_R/Z(a)), J_R={μ√Z/Z_R^(3/2)>h₀}, and
    W(t)=∫_[a,t]∩J_R R_fresh/μ dv.
All prior paid errors, including the actual old thermal donor tail, have a finite common upper constant. The exact record clock yields
    W(t) ≥ 3ρ(t)/2 − C_data(T)                        (3)
because L_R≥0. This is necessary on every smooth prefix in the putative finite maximal interval, not a new local sign condition. Stieltjes integration by parts of the signed absolutely continuous W against the nondecreasing running record ρ gives
    ∫_[a,t]∩J_R R_fresh/[μ(1+ρ)] dv
      = W(t)/(1+ρ(t)) + ∫_[a,t] W(v)/(1+ρ(v))² dρ(v).
With (3) the right side is at least (3/2)log(1+ρ(t))−C'_data(T); in detail ∫ρ/(1+ρ)² dρ=log(1+ρ)+1/(1+ρ)−1. Thus on a true singular history with ρ→∞,
    ∫_[a,t]∩J_R R_fresh/[μ(1+ρ)] dv → +∞.            (4)
This is a SIGNED divergence; no positive part was moved inside the physical ledger. It supplies a useful stronger sufficient target: a finite upper bound for this weighted signed integral would exclude all unbounded records. The original borderline log upper target remains unchanged and is less demanding than some ways of establishing this stronger sufficient bound.

## 3. Exact sharp instantaneous comparison retaining the full negative terms
At one fixed active time keep the actual full normalized receiver n, all present masks, μ, full σ_mid and negative squares. Write R_fresh in the exact form
    R_fresh = B_t(f,f) + ell_t(f) − D_0(t),
where B_t is the real symmetric polarization of the remaining signed T_f strain-square and exact masked pressure quadratic contraction, ell_t is the remaining linear strain commutator with its original −2ν coefficient, and
    D_0=σ_mid² + ν²X²/8 − ν²X_*²/16 − ν²X²/32 + ν²||d||²
        ≥ ν² X²/32 > 0.
Here X_* is the actual already allocated high tail in MID-CROSS; X>0 for a nonzero normalized L² n on R³. All D terms are the existing ones, not a new reserve. In particular σ_mid is the full actual value, not σ_f.

For a real solenoidal test velocity h within the same instantaneous mid mask define the Hilbert norm
    q_t(h)=ν∫ k |hhat(ξ)|²/D(k,t) dξ.
It satisfies q_t(f)=Q(t) and q_t(h)≥2ν²||Λ^(1/2)h||₂². For q_t(h)=1, define the single shared algebraic gain
    Γ(t)=sup_[q_t(h)=1] { B_t(h,h) + ell_t(h)²/(4D_0) }.    (5)
This is a universal upper comparison over test directions, NOT an assertion that all these h can occur as actual NS evolutions. Testing the exact actual f with h=f/√Q and completing the ONE scalar square yields
    R_fresh ≤ Γ(t) Q(t).                              (6)
If Q=0 then f=0 and R_fresh=−D_0, so (6) remains valid. The square is not charged a second time elsewhere. For clarity (5) is precisely the optimal scalar multiple bound on this frozen affine-quadratic form: for a direction h with q_t(h)=1 and amplitude r>0, the quotient is B_t(h,h)+ell_t(h)/r−D_0/r²; varying r and the sign of h gives supremum B_t(h,h)+ell_t(h)²/(4D_0). The rank-one correction keeps the negative constant's actual value and does not assume a negative pressure. An alternative sharper test on the genuine direction h=f/√Q alone avoids the supremum; it still requires a genuine signed bound.

A sufficient same-history closing estimate is now explicit:
    Γ(t) ≤ C_data(T) μ(t)(1+ρ(t)) on J_R,              (7)
or, more generally, finite integral of Γ(t)Q(t)/[μ(t)(1+ρ(t))] from above. Either together with (2) and (6) contradicts (4). In particular any singular history must have positive weighted gain unbounded in the sense that ∫ [Γ/(μ(1+ρ))]_+ Q dt diverges. A bound on heat-aligned amplitude by itself cannot establish (7). No assertion that (7) is necessary for regularity; it is a sufficient strategy to prove the desired global conclusion.

## 4. Honest obstruction in the available magnitude estimates
We tried the existing full support bounds, with no additional curvature allocation. For q_t(h)=1 and h supported below 2M, (2)'s norm definition gives ||∇h||₂≤C √M/ν. The same full-mask pressure grouping from MID-OUTPUT gives ||P_q T_h||∞≤C q³ ||∇h||₂²; sum q<4M geometrically. Strain shells obey ||P_q S_h||∞≤C q^(3/2)||∇h||₂. Retain the actual receiver pair masks by grouping smaller receiver unions for each output q and maximal receiver shell r (as in MID-RENEWAL); finite shell/mask overlap costs at most √(C[1+log(2+N/L)]). Denote this latter square-root factor by J_m.

The order-zero pressure-Hessian and strain-square estimates then yield
    |B_t(h,h)| ≤ C M⁴ J_m/ν².
For the commutator use the actual full λ=||∇n||₂² instead of the coarser N². In each receiver pair the smaller union has gradient norm ≤√λ and summing maximal shells costs at most J_m√λ by Cauchy–Schwarz. Hence
    |ell_t(h)| ≤ C M² J_m λ.
Since λ²≤X² by Cauchy–Schwarz and ||n||₂=1 and D_0≥ν²X²/32,
    ell_t(h)²/(4D_0) ≤ C M⁴ J_m²/ν²,
    Γ(t) ≤ C M⁴[1+log(2+N/L)]/ν².                   (8)
This is a valid but much too large absolute upper bound. In particular the allowed growth M∼Z and μ≳Z_R do not imply (7); at the front with Z=Z_R and μ∼Z this estimate allows a normalized gain growing like a power Z³, far above 1+log Z. It would be mathematically invalid to infer signed cancellation from the finiteness of Q. A sign-sensitive cancellation within B_t (actual pressure/strain) and its joint commutator direction is exactly what is missing. The completed square does not manufacture that cancellation.

## 5. Status / next focused test
DOKAZANO: (1)–(6) and coarse (8) on any actual smooth R³ prefix, including all active returns. UVJETNI sufficient closing test: (7), or a finite signed weighted integral in (4). OPEN: prove such bound from the actual full source/receiver history, without changing masks or introducing a reserve. Do not claim global regularity, or call the instantaneous supremum a physically attainable fluid. CORE should check modewise heat factor and signed integration-by-parts, and NEMESIS may compute the actual directional value B_t(f,f)/Q + ell_t(f)²/(4D_0 Q) and the original signed R_fresh/μ on accepted histories, not substitute a synthetic test direction. No new numerical PASS. ¾D₃ netaknuto.
