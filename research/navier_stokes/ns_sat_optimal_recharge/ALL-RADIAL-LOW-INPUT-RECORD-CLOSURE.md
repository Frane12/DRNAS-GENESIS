# Full radial low-input exclusion in newly born record-action quartets
24 December 2026. **Exact R³ partial bound for every smooth rapidly decaying prefix, ν>0.** Extends COMPARABLE-LOW-ADVECTOR-RECORD-CLOSURE to all parent shapes, including strongly unequal radial triads. Also enlarges the growing low parent-leg threshold. No new differential inequality with an unproved sign, no new dissipation debit.

## 1. Reference ledger and scales
Use exactly the signed high-observation birth kernel K_t(r,Λ) of the previous note, Λ=∑|ki|²; its value is bounded by A_R=C min(M(r)^−2,ν^−4/R²) and its Λ derivative by C A_R/R² for Λ~R². All births with nonzero kernel satisfy sqrt(Λ)≥R_low(L(r)) (monotonicity of R_low in the running record L, not of physical enstrophy). Put κ(r)=κ_*(1+L(r))^(4/5), with κ_* sufficiently small that R_low≥64κ everywhere. Fixed κ_* can be chosen because R_low grows exponentially in L, with a positive minimum of R_low/(1+L)^(4/5). Let ρ(k) be a bounded real even low-pass, zero outside |k|≤κ and 0≤ρ≤1. v=ρu, h=(1−ρ)u. Use actual full tangent
    N=N_vv+N_vh+N_hh,
    N_vv=−ℙ(v·∇v), N_vh=−ℙ[(v·∇)h+(h·∇)v], N_hh=−ℙ(h·∇h).
This decomposition is at birth only, not a separate flow. No time derivatives of cutoffs arise, since it is a linear partition of the already exact n=p'[N] integrand at each birth.

## 2. Remove comparable-parent restriction: retain exact low-pass boundary
Use g(k;U)=K_t(r,Λ)p(k;U), WITHOUT the comparability mask χ of the previous note. Extend g by the same norm-based kernel and symmetric cubic polynomial to off-triangle frequencies. Given low ℓ, base a1+a2+a3=−ℓ, V=û_v(ℓ), Ui=û(ai), hi=1−ρ(ai), the slot i cross replacement into ki=ai+ℓ is (apart from common −i)
    hi ℙ_ki [(V·ai) Ui + (Ui·ℓ) V].
The previous exact common-advection subtraction now yields the extra boundary
    ∑i hi(V·ai) g(a;U) = −∑i ρ(ai)(V·ai)g(a;U),
because V·ℓ=0. This term must be retained, and has coefficient ≤3κ |V| (rather than a high k). The remaining multiplier difference, projection and low deformation terms are as before with factor hi. The full identity thus has four pieces: cutoff boundary, radial multiplier difference, pressure projection difference, and deformation. For general a and k=a+ℓ with a·U=0,
    |a| |(ℙ_k−I)U| ≤ 2 |ℓ| |U|.
Indeed when |k|≥|a|/2 use (ℙ_k−I)U=−k(ℓ·U)/|k|²; when |k|<|a|/2, |a|<2|ℓ| and the orthogonal projection difference has norm at most one. At k=0 the bound also holds with an arbitrary conventional orthogonal Leray value. This explicitly handles a low or nearly cancelling RECEIVING leg, where the previous comparable estimate O(κ/R) cannot be used.

If any shifted or base multiplier is nonzero, R=max_i |ai| ≳ R_low ≫ κ and |ℓ|≤κ; at least two of the three base radii are comparable to R since their sum is −ℓ. The other can be arbitrarily small. Along any single shift, Λ~R²; cubic polynomial derivative O(R²) and kernel derivative bound give
    |g(shifted;U)−g(base;U)|≤C |ℓ|R² A_R ∏|Ui|.
Together with |g|≤C R³ A_R∏|Ui| and the projection bound, the exact four-piece sum is bounded by
    C (|ℓ|+κ) R³ A_R |V| ∏|Ui|.
Group ALL slots first, including across radial bands and cutoff edges. Only afterward sort quartets by their BASE maximum radius R. Use the two comparable large factors in L² and the remaining factor on the WHOLE ball |a|≤R in L¹:
    ||û_{~R}||₂²≤C R^−2 Z,
    ||û_{≤R}||₁≤(∫_{|a|≤R}|a|^−2 da)^(1/2)√Z≤C R^1/2√Z.
The convolution estimate is C R^−3/2 Z^(3/2), uniformly in ℓ; the six choices of large slots only change a fixed constant. The ball estimate is specific to dimension three and includes frequencies arbitrarily near zero. The low factor integral ≤Cκ^(5/2)√E using the ball volume and |ℓ|≤κ. The identical dyadic kernel sum from the previous note then yields
    |Q_vh birth integrand|≤Cν^−3 κ^(5/2)√E0 Z,
    |Q_vh(t)|≤C(u0,ν,κ_*)(1+L(t))².
There is no comparable-parent condition. This rigorously handles both radial transfer boundary and projection when the receiver is low. It estimates the full signed cross contribution after the cancellations, not each shell in isolation.

## 3. Low-low tangent in every parent shape
N_vv outputs |k|≤2κ. Nonzero high-observation parents containing that replacement necessarily have two other radii ~R≥c R_low≫κ. Pointwise |N_vv(k)|≤C|k|E by convective divergence form, giving ||N_vv||_1≤Cκ⁴E. Use the symmetric full cubic symbol O(R³) (even without high-pair cancellation), both remaining parent factors in L² ~R, and K≤Cν^−4/R². The sum after grouping over all receiving slots is bounded absolutely by
    C ν^−4 κ⁴ E Z ∑_{R≥cR_low} R^−1
    ≤ C ν^−4 (κ⁴/R_low) E0 Z.
The ratio κ⁴/R_low is bounded for all L≥0, since the denominator grows exponentially. Thus the ENTIRE low-low birth action is uniformly finite using only the actual energy clock. This is no artificial removal of generated low outputs.

## 4. Enlarge the low PARENT leg threshold
Use K_new(L)=max(K_*(1+L)^(2/3),κ_*(1+L)^(4/5)); both thresholds have R_low≫K_new by the earlier choice of constants and section 1. The proof in HIGH-HIGH-LOW-RECORD-CLOSURE gives, for parent low leg K≤K_new, high pair R, the joint signed symbol C K R² and absolute birth-integral bound after that cancellation:
    C [R^(3/2) K^(5/2) √E Z^(3/2) + K⁵ E Z] A_R.
For the first summand sum over all R as before, giving Cν^−3 K^(5/2)√E0 Z. For the second, unlike the old estimate, use the actual HIGH OBSERVATION restriction R≥cR_low at birth, so ∑ A_R≤Cν^−4/R_low², not merely Cν^−4/K². Sum dyadic K≤K_new: total ≤C[ν^−3 K_new^(5/2)√E0 +ν^−4 K_new⁵ E0/R_low²] Z. The first is O((1+L)²)Z and the second O(Z) since K_new grows polynomially and R_low exponentially. Thus the larger threshold also has O(1+L(t)²) action, with no change to the low observation cutoff or earlier signed cancellation. This pays arbitrarily noncomparable parents with the stated enlarged low leg, for all inner tangents.

## 5. Integrate exactly into the same allocation
Keep low observation, high initial history, near-spread and ultra-high sectors. Replace (do NOT add twice) the old low-parent sector by the larger section 4 sector. Replace the comparable cross allocation by the full cross and vv allocations of sections 2–3. Subtract their intersections with already paid sectors in signed fashion. The old near and ultra estimates apply to each solenoidal restricted N tangent: cubic energy cancellation differentiates in arbitrary solenoidal direction, and the same absolute Fourier convolution bound applies to each bounded-mask component, with finite constants. Likewise section 4 applies to each tangent. Hence subtracting intersection terms preserves O(1+L²) without applying unsigned shell masks before coherent sweeping cancellation. All estimates use only the one finite energy clock; no physical dissipation has been spent twice.

In quartic base-frequency terms we have now eliminated every newly born contribution involving a velocity frequency ≤κ: if the low frequency is an un-replaced parent input, section 4 closes it; if it enters the nonlinear replacement, it is included in sections 2–3, with smooth partition of weights. For a strict statement with a smooth low-pass choose ρ=1 on |k|≤κ/2 so the eliminated band is |k|≤κ/2. With no artificial truncation this leaves the genuinely coupled all-high N_hh quartets on parent configurations outside the already paid low-parent, near and ultra sectors. Smoothing transition contributions are explicitly carried, not zeroed.

**Main active all-high quartet interaction remains open.** No universal C bound or global regularity is inferred. The 24 rational algebra checks reproduce the exact four-piece identity (16 nonzero cutoff boundary cases, 24 nonzero pressure-projection and deformation terms). They are finite identity regression checks, not a numerical Navier–Stokes evolution and not a universal proof by testing. The continuum estimate is given above.
