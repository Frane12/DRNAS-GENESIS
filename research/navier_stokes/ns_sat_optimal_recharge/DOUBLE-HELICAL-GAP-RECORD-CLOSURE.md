# Double helical-gap closure inside the remaining all-high birth quartets
24 December 2026. **Exact R³ partial record-action bound on smooth rapidly decaying prefixes, ν>0.** The previous all-radial low-input closure stays in the same signed ledger. The new result concerns genuine high-high nonlinear generation with high unchanged parent legs; it does not require the parent radial triangle to lie in the previously closed near-equal sector.

## 1. Exact signed helical cancellation, before magnitude estimates
For k≠0 decompose the actual solenoidal Fourier mode U(k)=U_+(k)+U_−(k) by the orthogonal Hermitian curl eigenprojections
    Π^σ_k = (ℙ_k + σ i k×/|k|)/2,
    i k× U_σ(k)=λ(k,σ) U_σ(k),  λ(k,σ)=σ |k|,  σ=±1.
No polarization is excluded, and this includes the full pressure projection. Complex dot products in the convolution are bilinear; conjugate modes recover the real global integral. Curl commutes with the Laplacian and the Leray projection. The measure-zero k=0 has no effect on R³.

Take three parent helical slots A,B,C at a+b+c=0, with signed curl eigenvalues α,β,γ. Let Δ= A·(B×C). The original P pairing is <−Δ_x u, u×ω>. Pair the six permutations of the helical triad before bounding. The summed coefficient (ordered convention has the factor 1/6) is exactly
    [α²(γ−β)+β²(α−γ)+γ²(β−α)] Δ
    = (α−β)(β−γ)(γ−α) Δ.
This is a signed Vandermonde identity, not an absolute radial estimate. Every parent eigenvalue coincidence kills the whole cubic contribution for that helicity assignment. It holds also when one parent vector is a helical projection of the nonlinear replacement. The parent Laplacian decay rate depends on |a|²+|b|²+|c|², hence the identical causal kernel multiplies the grouped six permutations.

Now replace one parent leg (say c) by the actual nonlinear tangent N=P(u×ω) at the same birth. Its inner pair p+q=c, with signed curl eigenvalues ξ,ζ, combines the two inner orderings exactly:
    N^σ_c from inner pair = (1/2)(ζ−ξ) Π^σ_c (U_p×U_q)
in the ordered integral over p,q. This follows directly by antisymmetry of the cross product, retaining the pressure projection and the signs. The physical tangent in the remaining allocation is the high-high tangent N_hh; multiply the inner two vectors by the previously fixed high filter (identical for reversed orderings); the identity is unchanged.

Consequently the derivative n=p'[N] after these two cancellations is a sum of quartic terms with joint coefficient proportional to
    (α−β)(β−γ)(γ−α)(ζ−ξ) (A·[B×Π^σ_c(U_p×U_q)]).
Here α,β belong to the unchanged outer pair, γ belongs to the intermediate generated output, and ξ,ζ to the two inner inputs. All three replacement positions and all helicities are included. The expression is not pointwise nonpositive; the geometric triple/cross products can have either sign. No cancellation between separate physical viscosities is assumed.

## 2. A new jointly small sector, including far-separated pairs
At birth r set M=M(r), L=L(r). Use a symmetric indicator or bounded mask after the above equalities to select the product-gap region
    |α−β||ξ−ζ| ≤ G_*(1+L)²
with a fixed constant G_*>0. In particular this includes both helical pairs having gaps O(1+L), and configurations with one small gap compensating the other larger gap. It does NOT assume all four directions or all signed radii coincide. In this sector let R=max(|a|,|b|) be the outer pair scale and S=max(|p|,|q|) the inner pair scale. The intermediate |c|≤2R and Λ=|a|²+|b|²+|c|²~R². Thus |β−γ||γ−α|≤C R². Orthogonal projection has operator norm one; the coefficient after exact cancellations has absolute value bounded by
    C G_*(1+L)² R² |A||B||U_p||U_q|.
No bound is taken on unsigned sweeping before the helicity cancellations. This estimate makes no assumption on S/R.

The high observation kernel remains K_t(r,Λ)≤C min(M^−2,ν^−4/R²). Any parent mask for the earlier sectors is a multiplier bounded by one; use the NEW sector only on their complement and on the remaining high-high tangent. The nonlinearity has no hard frequency truncation.

## 3. Sum all radial pair separations
For dyadic R,S, the quartic integral at a+b+p+q=0, with each pair maximum in its dyadic annulus, has the following bounds via convolution Young (two L² and two L¹). Use ||U_{~Q}||₂≤C Q^−1√Z and ||U_{≤CQ}||₁≤C Q^1/2 √Z, valid on full R³ by the integrability of |k|^−2 near zero. Helical components are bounded by the full vector mode magnitude. Constants absorb finitely many signs and slot assignments.

* S≥4R with enlarged annular convention: the two inner inputs are both comparable to S, because p+q=c and |c|≤2R; for borderline bins simply include them in the comparable case. Use inner L², outer L¹ to obtain ≤C R S^−2 Z².
* R≥4S: the two outer inputs are both comparable to R, by the same triangle reasoning. Use outer L², inner L¹ to obtain ≤C S R^−2 Z².
* S~R: at least two of the four inputs have magnitude comparable to R (one maximizer in each pair); put these in L² and the others in the whole R-ball L¹. Obtain ≤C R^−1 Z².

After multiplying by R² from the joint coefficient and summing S, the first range gives ∑_{S≥4R} R³ S^−2≤C R; the second gives ∑_{S≤R/4} S≤C R; the comparable bins give C R. This controls arbitrarily widely separated pairs without a factor counting the number of active scales. Next sum R against the positive causal kernel:
    ∑_R R min(M^−2,Cν^−4/R²) ≤ Cν^−2 M^−1
by splitting at R~ν^−2 M; tails are geometric. Thus the ABSOLUTE value of the joint signed sector birth integrand, after the exact cancellations, is bounded by
    C G_* (1+L(r))² ν^−2 Z(r)²/M(r)
    ≤ C G_* (1+L(r))² ν^−2 Z(r).
Integrate over the entire birth history to t using ν∫Z≤E0 and L(r)≤L(t):
    |Q_double_helical_gap(t)| ≤ C G_* E0 ν^−3 (1+L(t))².
Fixed product-gap threshold gives a uniform bound. Constants are independent of number of record events, number of active scales and spatial cutoff. All statements are estimates on the actual smooth prefix, not claims about its unproved global existence.

## 4. Correct allocation and what is not closed
Keep the already paid low observation and high initial history, near-parent radial sector, low parent threshold, ultra-high parent tail, all radial low-input sector. Apply this new bounded selection only to the clean high-high birth terms of the remaining parent mask AFTER their complete cyclic/permutation grouping. Since the helicity product mask is defined by the nonlinear replacement slot and unordered inner/outer pairs, it does not break their internal antisymmetries. It is not a truncation of the NS trajectory; the complementary terms remain in the signed ledger. There is only one finite ∫Z clock (constant coefficients may add, never multiple physical dissipations). This closes a genuine all-high set even when the intermediate generated output has very different radius from the other high parents.

The main remaining active quartet set has |α−β||ξ−ζ| larger than the growing polynomial threshold, including broad-radial and opposite-helicity interactions. No bound of its cumulative sign has been derived. Do not equate exact helicity antisymmetry with global regularity. The included 24 helical cubic and 12 inner-pair Gaussian-integer tests are exact checks of the two algebraic identities with bona fide solenoidal curl eigenvectors, including 4 zero projected inner-pair examples. They do not prove the uniform dynamic bound by testing; the continuum inequalities above supply the sector bound. No numerical trajectories were run in this step.
