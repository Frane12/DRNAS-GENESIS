# Extreme output improvement: cubic actual A-radius

DOKAZANO selected pressure-output sector only. This is a replacement of the eighth-power radius in 0af03d70ad20048f39052e2162f9735208d437b8, not an additional pressure credit. Same fixed smooth NS solution on R³, ν>0, hypothetical finite T*. No future bound B3, no positive U lower, no new J_E/A or ¾D3.

Use U=||u||², Z=||ω||², A=||∇ω||², B3=||∇²ω||². On the candidate history Z has positive fixed-data floor by prior small-product exclusion; Be has a positive fixed-data floor by the entropy estimate; U≤U0. Choose fixed positive units a0,b0 and write a=1+A/a0≥1, j=B3/(b0 a^{3/2}). Constants can depend on fixed units, datum, ν, T*, ε. All estimates on smooth prefixes.

## 1. Available clocks and legitimate pressure norm

Recheck full gradient equation:
(∂t+u·∇−νΔ)∂jω=∂j(Sω)−(∂j u·∇)ω.
Testing against ∂jω gives |A′+2νB3|≤C Z^{1/4} A^{3/4} B3^{1/2}, by three L³ factors and interpolation. In particular A′+νB3≤Cν^-1 √Z A^{3/2}, |A′|≤Cν^-1√Z A^{3/2}+CνB3. Dividing by (A+a0)^{3/2}, with the exact primitive −2(A+a0)^−1/2, gives
∫j dt + ∫|A′|/(A+a0)^{3/2}dt ≤ C,
from the existing √Z clock (∫Z finite, finite T*). No bound on ||B3||∞ or any future H4 envelope.

H_p=∇²p_phys is order-zero CZ of tr(∇u)^2. In L², differentiating this product gives
||∇H_p||₂ ≤ C||∇u||∞ ||∇²u||₂ ≤ C Z^{1/8} B3^{3/8} A^{1/2}.
Last step is 3D homogeneous GN for ∇u (not an L∞ CZ estimate): its own L² norm is √Z, its own second derivative L² norm is √B3. All finite on smooth prefix. Smooth radial cutoff χ=1 on [0,1], χ=0 on [2,∞), 0≤χ≤1 nonincreasing: multiplier 1−χ(|k|/R) vanishes for |k|≤R. Therefore by Plancherel,
||H_e||₂ ≤ C R^-1 Z^{1/8} A^{1/2} B3^{3/8}.
This uses actual integrated B3 only through the above one clock.

## 2. Entire centered pressure source at cubic radius

Keep exactly the NF pressure source per s, ξ[hat p+(1+κY)y_e], κ bounded, 0≤ξ≤1, ds=2νc dt, c=Z/U. The true tensors contracting H are ρ n⊗n and ρ(b−B)n⊗n/Be, with zero-safe representation using ω⊗ω/Z. In 0af03... §3 their L² norms satisfy C a^{3/4}(1+log a) as a common upper. Also |Y|≤C a(1+log(1+B3/b0)) from the actual signed Kraw ratio, without assuming its future boundedness. Thus the whole absolute extreme contribution, per physical time, is bounded by
C (U/Z) R^-1 Z^{1/8} A^{1/2} B3^{3/8} a^{3/4}(1+log a) a(1+log(1+B3/b0))
≤ C R^-1 a^{9/4} B3^{3/8}(1+log a)(1+log(1+B3/b0)).
Here Z^-7/8 is paid by the positive candidate floor; important not to bound Z^{1/8} separately or introduce another growing A power.

Choose R=R_* a³, R_*>0 fixed sufficiently large for R≥K at all times (K^5=C_K Z²/M_Z≤C_K Z and Z²≤U0 A imply K≤C a^{1/10}). Substitute B3=b0 a^{3/2}j. The A exponent before R is 9/4+9/16=45/16; after R it is −3/16. For all a≥1,j≥0,
1+log(1+a^{3/2}j)≤1+(3/2)log a+log(1+j).
Thus the integrand is at most
C a^-3/16(1+log a)^2 j^{3/8}(1+log(1+j)) ≤ C(1+j).
Indeed sup_{a≥1} a^-3/16(1+log a)^2 is finite (write a=e^x); and j^{3/8}(1+log(1+j))≤C(1+j) by splitting j≤1 and j>1 (log(1+j)≤C j^{5/8}). No floor of j or B3 needed at zero. Consequently
∫ ξ |hat p_e+(1+κY)y_{e,e}| ds ≤ C
on the entire fixed history, also with harmonic w≤1. This covers the actual extreme centered coefficient, not just mean pressure. It is not a bound for all pressure output.

## 3. Exact motion and exchanges with middle-only pressure storage

Replace the prior radius throughout, not merely in a source bound. Define χ_l=χ(|k|/K), χ_m=χ(|k|/R)−χ(|k|/K), χ_e=1−χ(|k|/R), all nonnegative and sum exactly 1. Use E_m=.5∫χ_m |k|²|p̂|², D_m=∫χ_m |k|⁴|p̂|²≥||H_m||²; only middle pressure stock and its one exact square/edge (same PS identity h→m). Exact C_m, pressure response, low exchange and K movement remain as in 0af03... . Neither E_h nor D_h is separately credited. Same normalized coefficient U/(2ν²Z²) for E_m′. 
Pressure-gradient tail weaker bound from ∇H_p L^{3/2}≤C A and dyadic Bernstein is ||∇p_e||₂≤C R^-3/2 A (independent of j). Actual exchange with extreme, by gradient-Hessian identity and full u,
|∫ (u·∇) ∇p_m·∇p_e|≤||u||∞ ||H_m||₂ ||∇p_e||₂≤C U^{1/8} Z^{1/4} A^{17/8} R^-3/2.
After U/Z², Z^-7/4 bounded by candidate floor, A exponent 17/8−9/2=−19/8 at high A; hence this is finite over finite T*. Sign of exchange retained in exact equation, bound only its own magnitude.

For motion, R is AC on compact smooth prefixes, (log R)′=3A′/(A+a0), not assumed monotone. Shell of χ′ at |k| comparable R has ∫shell |k|²|p̂|²≤C R^-3 A² using the same weaker gradient tail with inner cutoff R/4. The extreme-boundary contribution to |M_m^mov| after U/Z² normalization is ≤C |A′| A²/[(A+a0)R³]≤C |A′|/(A+a0)^{3/2} (constants include fixed units; at high A the lhs behaves like |A′| A^-8). This consumes only the already verified derivative clock, not the pressure square. Low boundary untouched. All motion and all cross pressure signs are carried in the exact identity.

## 4. Scope of improvement

Radius now follows cubic rather than eighth-power A, still may lie far above actual active scales. The centered middle NF source and its corresponding single middle PS joint transport/strain/geometry square remain the actual remainder; intermediate regenerated donor, covariance activation, and adverse scalar terms likewise remain open. No automatic uniform signed bound, no global regularity claim. Neither alternative can be counted twice, original full J_E/A and protected ¾D3 untouched.