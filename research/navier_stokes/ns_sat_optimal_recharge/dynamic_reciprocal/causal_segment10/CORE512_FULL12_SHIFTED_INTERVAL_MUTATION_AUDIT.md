# Full 7+5 shifted representative and interval mutation

Frozen near_laplacian_gram_21 hash ddd3abef… previously actual Euler center+direction failure; exact all-term N235 from independent all512 moment gate. No new physical field, viscosity, epsilon, normalization, threshold, or shell cutoff. Two exact rational shifts as prior certified Euler. The code computes full 11 independent physical leaves (six non-viscous plus five viscous; seventh is aggregate). Viscosity ladder original, Euler raw separately. This diagnostic is periodic finite Fourier data, not a future NS evolution or R³ regularity claim.

## Exact polynomial path

Using previously archived notation, construct rational Fourier polynomials a=|q−pω|²/Z, h=h0=j−pρ, md=ω·divFJ/Z, ws=gradω:(gradω A_mat)/Z, hv=|Hessω|²/Z, fs=gradρ·A_mat gradρ, H2=|Hessρ|², HC=Hessρ:(gradρ⊗gradρ), R4=|gradρ|⁴, DL=d Deltaρ, DR=d|gradρ|², GD=grad d·gradρ, D2=d². All complete rational convolutions, no FFT interpolation nor spectral truncation. Exact mixed scalar Mmix=mean gradω:grad q. Coordinate derivative preserves Fourier support. Antisymmetric gradient annihilates ω and symmetric quadratic form gradρ, so q=A_mat ω and fs via A_mat are exact forms using actual velocity gradients. divFJ equality to expanded non-divergence term follows div ω=0. Physical tensor definitions unchanged.

Evaluate exact polynomial means weighted by log b or inverse r^k directly on shifted grid using separable direct trig contractions. Include mean b and B=meanρb. Let C=C0 for Qsp or B for QKsp, C0=1−eps mean b. All scalar means of unweighted polynomials are exact from zero Fourier coefficient; no floating integration of denominator normalizers. The independent physical leaves are:

1. mean(ab)−C mean a.
2. 2(mean(h²/r)+2νm mean(hρ/r)+ν²m² mean(ρ²/r)). This is exact integrated full hν²/r, including signed cross.
3. −2ν(mean(md b)−C mean md).
4. 2ν(B+C0)Mmix/Z for Qsp, or 4ν B Mmix/Z for QKsp.
5. −2ν(mean(ws b)+B mean ws).
6. −ν mean(fs/r).
7–11. V1=−2ν²(mean(hv b)+B mean hv); V2=−ν²(mean(H2/r)−2mean(HC/r²)+mean(R4/r³)); V3=4ν²(mean(DL/r)−mean(DR/r²)), alternative −4ν²mean(GD/r); V4=2ν²mean(DR/r²); V5=−2ν²mean(D2/r).
All subtraction is exact rational arithmetic on measured mean centers and error radii. Signed remainder stays signed; only error budgets use absolute values. All 7+5 physical terms restored once. V3 two complete continuum formulas must intersect. Aggregate seven uses exact sum V1..V5, never both aggregate and leaves in mutation.

## Separate arithmetic

Same independently audited conditional IEEE longdouble arithmetic as Euler representative, exact trig rational phases and Taylor, log range reduction/atanh; each polynomial direct evaluator uses coordinate width≤17 (K1 degree≤8), unit≤2^-64. Per-poly uniform abs point error τ L_P, τ=10^-15, L_P exact rational sum of abs real/imag coefficients. For provably nonnegative numerators only, clip rounding-negative point to zero without increasing error; signed numerators HC,DL,GD,md,ws,fs,hρ remain signed. Pairwise reduction depth≤24 on N235; use conservative rt=10^-17 for mean elementary sum/products and decimal round-trip. Denominator r true and clipped approximant both≥eps. Let dr=τ Lρ, dP=τ L_P, Wmax=bmax (integer exact bound 2^bmax≥1+16rho_upper) or eps^-k. Weight error dW=16dr+τ for log, or k dr eps^(-k-1)+rt(Wmax+1) for inverse power k=1,2,3 (mean-value derivative plus elementary products). Then weighted-grid numerical mean error≤dP Wmax+(L_P+dP)dW+rt(L_P+dP+1)(Wmax+dW+1). All coefficients and final combinations exact Fraction arithmetic, propagate radii linearly with actual signed centers. No cancellation needed for arithmetic estimates. Analytic grid-vs-continuum budget is separate exact Chebyshev moment gate on full physical leaves even if computation expands them, including direct/IBP V3 and full Hessian square. Code recomputes exact ν-specific Hν moment; all analytically bounded ≤ABS/32. Compare each leaf and 7-term aggregate across two shifts: require interval overlap and combined absolute error below original ABS; no relative-only trick.

## Signed adversarial mutations

Only use the intersection of two conditional continuum intervals per independent leaf. Strict sign requires interval excludes0. For a mask with at least two selected leaves and at least one certified positive/negative, let numerator lower sum absmin(I_i), denominator upper absmax(sum I_i). Their ratio is rigorous lower bound on cancellation ratio (zero denominator handled only if nonzero numerator proven). For tier 10^6,10^9,10^12 count only true lower bound passing. A simultaneous sign flip on a selected subset changes total by -2 sum subset; if 2 absmax(sum intervals)≤ABS, it is guaranteed scalar-only stealth despite actual corrupted signs. Any known nonzero-sign leaf catches that flip in the component sign audit. No mutation tier manufactured if the representative does not achieve it. Earlier exact near-helical 2-/4-sign masks across real fields remain distinct certified adversarial families; original numerical masks retained. The final workflow artifact is authoritative for achieved counts, not this methodology note.

No ¾D3/JE spending; original full baseline status immutable; new full representative if achieved is narrow conditional arithmetic certificate only.
