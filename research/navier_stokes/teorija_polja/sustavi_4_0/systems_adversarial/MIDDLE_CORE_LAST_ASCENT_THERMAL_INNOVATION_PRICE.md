# DRNAS — srednja jezgra: cijena trajanja stvarne obnove do idućeg rekorda
31.12.2026. **GLOBAL REGULARITY — OPEN.** Follow-up ONLY to [MID-HEAT-GRAM](MIDDLE_CORE_HEAT_GRAM_HARMONIC_RENEWAL_PRICE.md). This uses the same full source, actual heat, ordinary energy and disjoint final ascent intervals. It proves an additional renewal-duration constraint at higher frequencies than the previous 1/3 harmonic amplitude gate. It does NOT turn a gradient amplitude price into a signed pressure-work upper bound. Protected ¾D₃ untouched.

## 1. True final ascent, not an assumed monotone episode
Consider a single smooth unforced R³ history, E=||u||₂²/2, Z=||ω||₂²/2, F=−Π div(u⊗u). For complete first doublings M_j=2^j Z(a), let t_j be the first time Z=M_j; t_{j+1} the first time Z=2M_j. Let s_j be the LAST time in [t_j,t_{j+1}] with Z(s_j)=M_j. Continuity guarantees existence. On I_j=[s_j,t_{j+1}], h_j=t_{j+1}−s_j>0,
    M_j≤Z(v)≤2M_j   for all v in I_j,                  (1)
even when the curve is nonmonotone between these values. The I_j have disjoint interiors. No deletion of earlier returns in the original signed R_fresh ledger; these are only subintervals used for a necessary lower price. Let E_j=E(s_j)>0 (if it is zero, the nonzero record cannot occur). Ordinary energy E′=−2νZ gives
    Σ_j M_j h_j ≤ E(a)/(2ν).                           (2)

Freeze ANY actual Fourier submask P_j of the already registered mid field at t_{j+1}, or use a full-field diagnostic low-pass. Suppose its support is k=|ξ|≤B_j for some positive finite dimensional B_j. No change to donor/receiver masks in the signed upper ledger. Define the actual gradient innovation
    g_j = Λ P_j[u(t_{j+1})−e^{ν h_j Δ}u(s_j)]
        = ∫_(s_j)^(t_{j+1}) Λ e^{ν(t_{j+1}−v)Δ} P_j F(v) dv,
    η_j = ||g_j||₂²/(2M_j).                            (3)
This is the actual full-source Duhamel innovation in that specific ascent, not the longer common ancestor f(t) of MID-RENEWAL. They must not be identified without a comparison. It is legitimate to compute both on the same field. All pressure and phases are implicit in the true Π div(u⊗u). The exact projection (3) follows from the full NS solution; no artificial independence of windows.

## 2. Modewise cap and exact duration factor from ordinary energy
For every ξ≠0 the true full Leray symbol is
    Fhat(v,ξ)=−i Π_ξ widehat(u⊗u)(v,ξ) ξ.
Fourier product Cauchy–Schwarz (equivalently the L¹ tensor norm) gives
    |Fhat(v,ξ)|≤C k ||u(v)||₂²≤C k E_j,                (4)
since E decreases. This is a physical full-force upper bound, not a component sign assertion. For each admitted mode, (3) and (4) yield
    |ghat_j(ξ)| ≤ C E_j k² ∫_(s_j)^(t_{j+1}) e^{−νk²(t_{j+1}−v)}dv
               = (C E_j/ν)(1−exp(−νk² h_j)).
Integrating over the actual mask (bounded by the ball B_j) and using the elementary 1−exp(−x)≤min(1,x) shows
    ||g_j||₂² ≤ C E_j² B_j³/ν² min{1,(ν B_j² h_j)²}.  (5)
In particular (positive η_j only),
    h_j ≥ c sqrt(η_j M_j)/(E_j B_j^(7/2)),
    η_j M_j ≤ C E_j² B_j³/ν².                          (6)
The first inequality is a duration requirement; the second is amplitude saturation of the same heat factor. Keep the actual time factor when testing short ascents.

Multiplication of the duration requirement by M_j and summation using (2) proves the stronger shared necessary price
    Σ_j sqrt(η_j) M_j^(3/2)/(E_j B_j^(7/2)) ≤ C E(a)/ν. (7)
All sums may first be taken over finite subsets, then monotone limit. No inverse of η_j, no claim of finite number of returns, and no new energy reserve. This uses exactly the ordinary energy on disjoint physical intervals.

## 3. Additional exclusion up to the 3/7 frequency exponent
For B_j≤B M_j^p with fixed dimensioned B, p≤3/7, on any infinite subset where η_j≥δ>0, the jth term in (7) is at least
    c_(B,δ,E(a)) M_j^((3−7p)/2).
For large M_j this does not tend to zero. Therefore such an infinite subset is impossible. At the endpoint p=3/7, (7) gives Σ sqrt(η_j)/E_j<∞ and hence η_j→0; the statement is even stronger when E_j decreases to zero.

A purely physical sufficient witness for positive innovation (same mask at both ends) is large endpoint occupancy: if
    ||Λ P_j u(t_{j+1})||₂²/(2 Z(t_{j+1})) ≥ 1/2+δ,
then by (1) and heat contraction,
    ||g_j||₂ ≥ sqrt(2M_j)(sqrt(1+2δ)−1),
so η_j≥(sqrt(1+2δ)−1)². This yields a full-field diagnostic consequence independent of the mid mask: for EVERY fixed B and δ>0, at most finitely many first-doubling endpoints of an infinite record chain can have more than 1/2+δ of their enstrophy at k≤B M_j^(3/7). (Use the full fixed low-pass as P_j.) Equivalently limsup of that low-frequency fraction is ≤1/2 for each B. This is a necessary spectral escape of actual large-record fluid, not a claim that the mid donor innovation always carries majority energy or that low-energy high modes cannot do signed work. The original 1/3 harmonic result concerned a different longer ancestor, so this is not a blanket substitution of 3/7 for it.

## 4. The same Gram budget catches sufficiently fast higher-frequency renewals
Use the actual heat-aligned projection on (3), now on pairwise disjoint I_j. With D_j(k)=(1−exp(−2νk²h_j))/(2ν), the modewise squared forcing cost, weighted by k^(−3), obeys
    Σ_j ∫_(k in P_j) k^(−3)|ghat_j|²/D_j(k) dξ
         ≤ A_F=∫||Λ^(−3/2)F||₂² dv ≤ C E(a)²/ν,     (8)
by the previous full-source estimate. On the admitted modes D_j(k)≤D_j(B_j)≤min(B_j² h_j,1/(2ν)), hence
    Σ_j 2η_j M_j/[B_j³ D_j(B_j)] ≤ A_F.               (9)
In particular each of Σ η_j M_j/(B_j^5 h_j) and Σ ν η_j M_j/B_j³ is finite (two consequences of the SAME inequality; never add them as independent prices). If B_j≤B M_j^p, η_j≥δ and h_j≤C M_j^(1−5p) on infinitely many complete final ascents, (9) is impossible. This is conditional on the actual duration; no artificial fastest-path assumption for p>3/7. It shows specifically why an arbitrarily compressed fresh renewal at such a scale cannot evade the finite ordinary source action merely because its saturated heat price is cheap.

## 5. What remains of the sole target
The exact first-ascent price (7)–(9) constrains amplitude, scale and duration together. A positive fixed innovation at p>3/7 can evade (7) if the ascent is long enough relative to its scale and (9) is summable; tiny η_j can also evade these amplitude bounds while having large signed leverage. No proof that the actual remaining R_fresh/μ demands a positive η_j in these masks yet. The required upper bound on the actual masked fresh double-time pressure/strain and linear commutator, full radial subtraction and existing negative squares is still
    ∫_(J_R) R_fresh/μ dt ≤ 3ρ/2 + log[(2+ρ)log(2+ρ)] + C_data
on the stipulated divergent-weight first-front set, or the corresponding currently active component excess. **OPEN.** Do not confuse (7) and (9) with this signed upper bound, modify the masks, or spend ¾D₃. The next concrete task is to extract the actual signed leverage of the higher innovations in (3) relative to their measured prices, including all cross terms. NEMESIS should record exact s_j,t_{j+1}, h_j, same P_j at both ends, full g_j and the independent signed numerator, with accepted space/time controls and no inferred phases or future fit. No new simulation or proof of global regularity. ¾D₃ netaknuto.
