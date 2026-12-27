# NS LOW-BAND-DEBIT01 — two closed full-space weighted budget obligations

**Proof gate:** this removes two explicitly split terms of the existing HANDOVER29 / CUMULATIVE-PRESSURE02 residual. It does not replace the remaining open signed high-frequency closure with another open bound. No DNS, fit, finite SAT extrapolation, or new hypothesis.

Let u be a smooth finite-energy divergence-free solution of unforced 3D NS on R³, ν>0, with enough decay/regularity for the previously established identities on its smooth lifespan. Use E=||u||₂²/2, Z=||ω||₂²/2, E′=−2νZ, dτ=Zdt, M(t)=sup_{s≤t} Z(s), w=(Z/M)^(4/3), r=|ω|, a=(ξ·Sξ)_+, W_j=∫r²a^j, K=(W₃/2)^(1/3)M^(−4/3). Let C_X=w 1_{F>0}/Z³, C_K=2K/(ZW₃), β=C_X+3C_K a² in the X+6K identity. When K is clipped, include the active clip indicator in C_K; define the corresponding term zero at W₃=0. The zero-flow case Z₀=0 is trivial (finite-energy solenoidal curl-free field vanishes); assume Z₀>0.

## Exact common weight bound
Hölder W₂≤(2Z)^(1/3)W₃^(2/3). Therefore, at all nonzero-denominator times,
Z∫βr² = 2w 1_{F>0}/Z + 6K W₂/W₃
≤ (2+6) Z^(1/3) M^(−4/3) ≤ 8/Z₀.
This also holds for every clip and extends the integral by nonnegativity. It uses no bounded-enstrophy assumption: M≥Z≥0 and M≥Z₀ before any prospective singularity.

## Theorem 1 — fixed low-frequency pressure Hessian debit
Take Fourier convention p_hat(k)=∫e^(−ik·x)p(x) dx; inverse factor (2π)^−3. Let Λ>0 be a fixed physical Euclidean Fourier cutoff, Hlo = ∇²p projected onto |k|≤Λ, Hhi=Hp−Hlo. Poisson q=−Δp=∑_{ij}∂ᵢuⱼ ∂ⱼuᵢ, and diagonal Cauchy gives ||q||₁≤||∇u||₂²=2Z. For any unit e,
|eᵀ Hlo(x)e| ≤ (2π)^−3 ||q||₁ ∫_{|k|≤Λ}(e·k̂)² dk
= ||q||₁ Λ³/(18π²) ≤ Z Λ³/(9π²).
Here ∫sphere (e·n)² dΩ=4π/3; the Hessian is real symmetric and the operator norm is the supremum of the absolute Rayleigh quotient. Hence
∫₀^{τ(T)}∫ β |ωᵀ Hlo ω| dx dτ
≤ [8Λ³/(9π²Z₀)] ∫₀^T Z(t)dt
≤ 4Λ³ E₀/(9π²νZ₀).
This is uniform in T, largest attained Z, number of records, spatial and temporal refinement for **fixed Λ**, full R³ normalization. For comparison the alternative ||Hlo||op∞≤EΛ⁵/(25π²) bound follows by the pressure representation based on u⊗u, directional angular identity ∫sphere(e·n)²(n·u)²=4π(|u|²+2(e·u)²)/15 and radial power. Its debit bound is 8Λ⁵E₀T/(25π²Z₀); using the first bound needs no T. Either proof controls only fixed low modes.

## Theorem 2 — fixed low-frequency strain turning debit
Let Slo be the same Fourier projection of S and Shi=S−Slo. By Plancherel/Cauchy on the entire tensor and the fact ||S||₂²=Z for solenoidal decaying R³ fields,
||Slo||²_(∞,F) ≤ |B_Λ|/(2π)³ ||S||₂² = Λ³Z/(6π²).
At r>0 let Πξ=I−ξ⊗ξ and Vlo=|Πξ Slo ξ|². Set weighted zero-set contributions zero. Then
∫₀^{τ(T)}∫ β r² Vlo dx dτ ≤ [8Λ³/(6π²Z₀)] ∫₀^T Z dt
≤ 2Λ³ E₀/(3π²νZ₀).
The exact turning decomposition V=|ΠξSξ|²=Vlo + 2(Πξ Slo ξ)·(Πξ Shi ξ)+|Πξ Shi ξ|² has a signed mixed term: this proof does not remove it. Young would trade mixed term for an extra positive high-mode coefficient; do not silently spend the same debit twice or assume that such a trade closes the high-mode sign.

## Accounting and scope
Split the **original** common β-weighted pressure Hessian term linearly into low/high before a reflected-square rewriting; if applying the reflected identity to high pressure, use its filtered Poisson source qhi, not the full q. Do not count low pressure twice. The sum of both absolute/positive low-only debits is at most 10Λ³E₀/(9π²νZ₀). This is a genuine removal of two terms from the previously unclosed signed cumulative budget, with no new premise. The high-frequency pressure, high and mixed turning, indefinite viscous terms and actual signed residual remain open. No uniformity as Λ→∞ or adaptive cutoff claimed; constants scale as the original weighted functional when Λ covaries under NS scaling. Periodic Fourier sums have different constants. No global regularity claim. Two independent mathematical audits confirmed the normalization, angular constants, Hölder coefficients, and clip handling. Comparison with earlier repository line of work: FEEDBACK10 real-space far strain and previous conditional local pressure flux are not this explicit common-weight frequency debit; search found no exact match (not an exhaustive novelty claim).
