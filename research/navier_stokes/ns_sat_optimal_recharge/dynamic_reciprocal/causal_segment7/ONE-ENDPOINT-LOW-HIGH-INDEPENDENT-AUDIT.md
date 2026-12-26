# Independent audit of fresh low/high endpoint sectors — clipping constant clarification
26 Dec 2026. Independent verification of root a9389d41 and 41fd67a7: correct conditional source masks, exponents, convolution and summability. No new credit.

Clarification of 24d11f73: the pointwise claim |div(|∇v|∇v)|≤2|∇v||D²v| with Frobenius Hessian is not generally true (√3+1 works instead). The integrated constant 2 is unchanged by the following direct proof. Let T_L be the scalar Lipschitz clipping and smooth H² v with finite gradient energy. Integrate |∇v|∇v against ∇T_L. Chain rule almost everywhere, regularization of |∇v| and spatial cutoffs give
 ∫_{|v|<L}|∇v|³ = −∫ T_L div(|∇v|∇v).
Expand divergence as |∇v|Δv+(∇v)^T D²v ∇v/|∇v|, with zero at a zero gradient by the regularized limit. Bound the two terms by separate Cauchy–Schwarz:
 |∫T_L |∇v|Δv|≤L||∇v||₂||Δv||₂,
 |∫ T_L (∇v)^T D²v ∇v/|∇v||≤L||∇v||₂||D²v||₂.
Plancherel on R³ gives ||Δv||₂=||D²v||₂. The original integrated bound 2L||∇v||₂||D²v||₂ follows, including level sets by a.e. derivative zero on the fixed level. The vector inequality (sum of three gradient-row norms squared)^(3/2)≤√3 sum of cubes and Cauchy over components give original 2√3 L√(ZA). No change to derived Lp thresholds.

Low selector proof checked: same signed cO−C P_partner, pay fast negative cost only when s≤Kr; min≤Lp forces respective two paid gradient caps Lp and K Lp. Young ||K_j||_(6/5)∼r_j^-1/2, L¹∼1, convolution L³ and Cauchy yields the exponent L^(2/3)(ZA)^(1/3); resulting geometric factor (r_j/Rfar)^δ1. High selector proof checked: max≥T_hi, both paid partner factors bounded below by T_hi and T_hi/K whenever second cost is required; |||u|1_{|u|≥λ}||₁≤2E/λ and K_j∞≤C r_j^-3 gives C E r_j^-3 Z/T_hi=C(Z+a)(r_j/Rfar)^δ2. Earlier own/partner inequality itself used with prior certified constants; no new coercive constant or implicit extra D3. Each allocation only on fresh matching Q, previous retained P_H excluded, own lower bound not an additional spectral reserve. Geometric sum inward independent of moving Rfar. Both bounds valid on smooth prefixes and use known finite ∫Z and ∫a. No full coverage or uniform generic cumulative remaining bound.

CORE refined adversarial family 8107a1ad: different initial data, data-dependent shrinking microscopic profile, not a single divergent trajectory. Original complete master still has other unpaid bJ_other and U_actual_unmatched. Continuum certificate for periodic finite-Fourier witness not R³ regularity proof.
