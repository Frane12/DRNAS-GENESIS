# Comparable parent triads: signed low-advector and low-strain feedback closure
24 December 2026. **Exact partial R³ estimate on every smooth rapidly decaying prefix, ν>0.** No new viscosity payment, no continuum conclusion from sampled fields. Extends the same signed causal record ledger, not a second budget.

## 1. Definitions and scope
Use E=||u||²/2, Z=||ω||², H=P-D=Z'/2, M=max_{s≤t} Z(s), L=log(M/Z0), μ=dL/(2M²), ν∫Z≤E0. The nonlinear velocity tangent is N(u)=−ℙ(u·∇u), with full Leray pressure projection. At parent triple k1+k2+k3=0, use the symmetric cubic production multiplier p with ordered expression
    −i |k3|² (k2·U1)(U2·U3)
averaged over all six permutations. Integrate over ordered triples with consistent Fourier normalization. The parent rate is Λ=∑|ki|², and the nonlinear derivative n=p'[N] is the sum of its three multilinear replacements. All are exact under the full dynamics (including generated modes). The remaining high observation kernel is
    K_t(r,Λ)=∫_r^t (1−θ(Λ/R_low(L_s)²)) exp(−νΛ(s−r)) dμ(s),
with the existing smooth cutoff θ. At fixed birth r and endpoint t,
    |K_t| ≤ C min(M(r)^−2,ν^−4/Λ),
    |∂_Λ K_t| ≤ C Λ^−1 min(M(r)^−2,ν^−4/Λ).
For the second bound, |Λ∂Λθ| is bounded on its support and νΛh exp(−νΛh)≤C exp(−νΛh/2); use μ total tail ≤1/(4M²) and μ'≤Cν^−3. These bounds are uniform in all smooth prefixes. No derivative in time of a birth mask is being omitted: this is a partition of the Duhamel birth integrand, not a new truncated PDE.

Use a smooth symmetric scale-invariant parent comparability mask χ(k)=∏j χ0(|kj|²/Λ), with χ0=0 at ≤1/32, =1 at ≥1/16, bounded between. Its support has min |ki|≥max |ki|/sqrt(32)>max |ki|/8. Let
    κ(r)=κ_* (1+L(r))^(4/5),
v=low-pass u on |ℓ|≤κ (smooth cutoff, 0 to 1), h=u−v. Choose fixed κ_* sufficiently small relative to the already fixed R_* of the growing low observation rate so every χ-supported nonzero K parent has min |ki|≥16κ. This is possible because R_low(L)/((1+L)^(4/5)) has a strictly positive minimum for L≥0 (exponential growth at infinity). For smooth low cutoff with support up to κ, all high base frequencies shifted by ℓ remain in h=u there.
Split N into the low-low, cross, and high-high tangents from v+h. The cross tangent is exactly N_cross=−ℙ[(v·∇)h+(h·∇)v]. Only this cross tangent in comparable parents is estimated below. Low-low cannot reach these parent outputs, and N_high-high remains open. This is a new inner-interaction split distinct from the existing high-high-low PARENT split: all three parent legs here are high.

## 2. Joint cancellation of coherent sweeping
Define the trilinear form g(k;U)=K_t(r,Λ)χ(k)p(k;U), extended by that same polynomial and norm-based multiplier to triples not summing to zero. Strip the common imaginary factors when taking bounds. On a quartet consisting of a low ℓ and base modes a1+a2+a3=−ℓ, let V=û_low(ℓ), Ui=û(ai); ℓ·V=0 and ai·Ui=0. The cross replacement in slot i uses output ki=ai+ℓ, other slots aj, and is (ignoring the common −i)
    ℙ_ki [(V·ai) Ui + (Ui·ℓ) V].
In the advective part add and subtract the SAME g(a;U) for every slot. Then the common coefficient is exactly
    ∑i (V·ai) g(a;U) = −(V·ℓ) g(a;U) = 0.
This is the coherent advection cancellation across all parent slots and their shifted radial rates, not a sign assertion about any individual shell. The exact remaining terms are:
    ∑i (V·ai)[g(a shifted i;U)−g(a;U)]
    +∑i (V·ai) g(a shifted i; U with slot i replaced by (ℙ_ki−I)Ui)
    +∑i (Ui·ℓ) g(a shifted i; U with slot i replaced by ℙ_ki V).
The second and third terms retain Leray pressure response and low deformation, respectively. Neither is dropped. A sharp radial-shell mask used before this cancellation would create spurious boundary terms; χ and the causal observation mask above are smooth and their derivatives are included in the first difference. No assumption of monotone scale energy or loss of signed flux.

## 3. Bound after the cancellation
Whenever a shifted or unshifted multiplier can enter, all base radii are comparable to R=max|ai| and R≫κ. The polynomial p has degree 3 in frequencies. The smooth scale-invariant χ has derivative C/R; the kernel derivative is as in section 1. Hence along the shift by ℓ,
    |g(shifted;U)−g(base;U)| ≤ C |ℓ| R² A_R ∏|Ui|,
where A_R=min(M^−2,Cν^−4/R²). Even if the segment crosses support boundaries this follows by integrating the derivative, zero outside smooth support. If either endpoint is nonzero, the base and intermediate radii are comparable; if neither endpoint is nonzero the difference is zero. Also
    |(ℙ_(ai+ℓ)−I)Ui| ≤ C |ℓ|/R |Ui|,
from ai·Ui=0, and |ℙ_ki V|≤|V|. The exact joint remainder therefore has common bound C |ℓ| R³ A_R |V|∏|Ui|. Compared with unsigned sweeping the extra factor R is replaced by the true low gradient |ℓ|.

Only now sum over base radial dyadic annuli (arbitrary placement, not differentiating an artificial shell truncation). Two high L² and one high L¹ yield
    ∫_{a1+a2+a3=−ℓ, |ai|~R} ∏|û(ai)| ≤ C R^−3/2 Z^(3/2),
uniform in ℓ by convolution Young, using ||û_R||₂≤C R^−1√Z and ||û_R||₁≤C R^1/2√Z.
The low integral ∫_{|ℓ|≤κ} |ℓ||û(ℓ)|dℓ≤C κ^(5/2)√E via Cauchy and volume. Consequently the whole joint cross birth contribution is bounded in absolute value AFTER the exact cancellation by
    C κ^(5/2) √E Z^(3/2) ∑_R R^(3/2) min(M^−2,Cν^−4/R²).
Splitting the dyadic sum at R~ν^−2 M gives ≤Cν^−3 M^−1/2, hence
    |joint cross birth integrand| ≤ Cν^−3 κ(r)^(5/2) √E0 Z(r).
Integrate over birth r using κ^(5/2)=κ_*^(5/2)(1+L(r))² and ν∫Z≤E0:
    |Q_comparable,cross(t)| ≤ C(u0,ν,κ_*) (1+L(t))².
Fixed κ gives a uniformly finite contribution. The estimate does not depend on maximum resolved frequency, number of reentries, or smooth-prefix lifetime. The actual residual signs can be positive or negative. This is an upper control of their signed sum; it is not individual shell braking.

## 4. Merge with the existing allocation (no double count)
The low observation sector and high initial history remain unchanged. The existing near-equal, high-high-low parent and ultra-high birth closures remain first in priority. χ has no overlap with the designated high-high-low parent region where min/max≤1/8. Near and ultra intersections can be subtracted from the estimate above: for either intersection the existing absolute estimate AFTER its own energy cancellation applies also to the cross tangent. Indeed the differentiated cubic energy cancellation is algebraic for every solenoidal replacement; the convolution estimate ||N_cross||_{dot H^−1/2}≤CZ continues to hold by restricting the same convolution to v/h and taking the sum of the two orderings (bounded cutoffs). The ultra-high estimate uses the high un-replaced parent tail and this same convolution estimate (or its low-ball L¹ consequence). Thus the overlap absolute action has exactly the earlier O(1+L²) (near) and uniform (ultra) bounds. No time endpoint or cutoff term has been used twice. Subtract the intersections in the signed ledger; the remaining comparable-cross term alone is O(1+L²). This does not claim the sum pays for physically distinct dissipations: all terms are bounded against the same finite ∫Z clock with finite summed constants.

## 5. Explicit remaining obligation
Comparable parents in the original active band fed by high-high inner interactions, and noncomparable all-high parents outside earlier closures, still lack the required cumulative estimate. The new result eliminates the shared large-scale transport contribution and controls the actual low-strain/pressure correction for a growing low input band inside all-high parent interactions. It does NOT control arbitrary comparable high-high interactions, validate every flow, or prove global regularity. Existing record contradiction is still conditional on the remaining signed budget. No new simulations or spatial-resolution claims. The attached 12 rational algebra checks test the three-term shifted multiplier equality and nonzero projection/strain terms; they are not a continuum certificate of the estimate or a dynamic trajectory.
