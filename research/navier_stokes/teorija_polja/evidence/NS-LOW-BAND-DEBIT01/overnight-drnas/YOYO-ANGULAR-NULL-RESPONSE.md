# YOYO angular null structure: pressure and actual delayed advective response

Local consolidated evidence, no remote write. Full unforced smooth strong R³ NS, H⁵ initial data as in previous reference lemmas. Definitions, weighted K clock and reference are those of YOYO-HH-SOURCE-WEDGES.md. These are additional disjoint source sectors; existing W4/24 and half-angle reserve remain unspent. No global proof.

## J. All-ratio angular null wedge of pressure at the critical exponent 3/4

For any real divergence-free c (the actual recent response of the fixed-lag reference), use inverse Fourier normalization (2π)^−3. Let p+q=k, θ=angle(p,q), and let dyadic shells A_P={P≤|p|<2P}, P=2^n Λ, n∈Z, with Q similarly. Here Λ=Λ_B satisfying Λ³=Λ0³M/Z0. At an endpoint, restrict to the exact complement of already paid low output and remote-input pressure wedges, and within this complement select

sin θ ≤ a(P,Q)=min(1,(Λ/max(P,Q))^(3/4)).

Symmetric reality-preserving masks make the pressure splitting exact. Incompressibility yields the exact Fourier null symbol
q_cc_hat(k)=−(2π)^−3 ∫ (q·ĉ(p))(p·ĉ(q)) dp,
whose absolute value integrand is bounded by |p||q| sin²θ |ĉ(p)||ĉ(q)|. The directional pressure Hessian multiplier k_i k_j/|k|² has operator norm one; thus its masked Hessian L∞ operator norm is at most (2π)^−6 times the joint (p,q) integral of that bound. The integration over k and p changes variables to p,q with Jacobian one. No sharp Fourier Lp multiplier is used.

Set f(p)=|p||ĉ(p)|. For fixed p, the angular integral of sin²θ over sinθ≤a is ≤16π a⁴ on the sphere: for a≤1/√2 substitute x=sinθ in the two polar caps to get ≤√2π a⁴; for larger a the entire integral is 8π/3≤(32π/3)a⁴. Therefore the nonnegative kernel sin²θ 1_{sinθ≤a} on A_P×A_Q (with any previous exclusions) has row integral ≤ C Q³ a⁴, column integral ≤C P³ a⁴, C=112π/3. By Schur/Cauchy the block operator L² norm is ≤C(PQ)^(3/2)a⁴. If max(P,Q)≥Λ this equals CΛ³(min/max)^(3/2); for max<Λ it is at most the same quantity. With x_n=||f 1_{A_P}||₂, the sum is bounded by CΛ³ Σ_{n,m}2^(−3|n−m|/2)x_n x_m ≤ CΛ³ [1+2/(2^(3/2)−1)]||f||₂². All scales, all ratios, and the critical endpoint exponent 3/4 are controlled without a logarithmic loss.

By Plancherel this proves
||H_p,angle||_{∞,op} ≤ C_ang Λ³ ||∇c||₂²,
C_ang = (112π/3)(1+2/(2^(3/2)−1))/(2π)^3.
The previous K pressure coefficient in physical time is ≤M^−4/3 Z^(1/3)≤M^−1. Since ∥∇c∥²≤4(Z+Z_v), the additional cumulative absolute debit is ≤(4 C_ang Λ0³/Z0)∫(Z+Z_v)dt, finite by the energy and already proved fixed-lag reference clock. No pressure sign assumption, no further reserve. This proof includes arbitrarily high input and output scales and arbitrary magnitude ratios, including remaining near-cancellation wedges; previously removed families are excluded first. This is a true joint-frequency angular-measure improvement over using only a single-output Cauchy bound (which gave the narrower 3/2 exponent for comparable output). It does not restrict c to actual instantaneous unsafe frequency shells: propagated c need not preserve such support.

## K. Direct angular HH forcing of the actual affine response, endpoint exponent 1/4

In the *actual u* direct-source ledger, first remove F_far and both orientations of the previously absorbed asymmetric and safe-shell masks. Define one remaining orientation by |p|≤|q| (ties negligible or weight 1/2), q in shell Q=2^n λ, n≥0, and require
|k|=|p+q|≥Q/4, sin θ(p,q) ≤ a_Q=min(1,(λ/Q)^(1/4)).
This includes interacting unsafe shells; no actual safe-amplitude assumption in this sector. The symmetric tensor operator on divergence-free test v is −P div of masked convolution [û(p)⊗v̂(q)+v̂(q)⊗û(p)]. Denote L_ang,u(v). At v=u it represents precisely the two orientations of this original stress contribution. It preserves reality. Outputs for a q shell satisfy Q/4≤|k|<4Q. Divergence-free p·û(p)=q·v̂(q)=0 makes the absolute divergence integrand bounded by (|p|+|q|)sinθ |û(p)||v̂(q)|≤4Q sinθ |û(p)||v̂(q)| (Leray norm ≤1).

For fixed q, integrate the scalar kernel |û(k−q)|sinθ χ in k, replacing by p=k−q. Cauchy–Schwarz, |p|≤2Q and the angular integral bound from J give ≤C||û||₂ Q^(3/2) a_Q². For fixed k, integrate it in q, replacing by p=k−q. The identity sin∠(p,q)=|k|/|q| sin∠(p,k) with Q≤|q|<2Q and Q/4≤|k|<4Q implies sin(p,k)≤8a_Q and sin(p,q)≤4 sin(p,k). The same angular-volume and Cauchy bound applies (a capped at 1, fixed factor 8^4). Hence Schur gives L² operator norm for this kernel ≤C||û||₂ Q^(3/2) a_Q², uniformly in all other masks or time. Multiply by 4Q and Fourier normalization. Since Q≥λ, Q^(3/2) a_Q²=λ^(1/2)Q exactly. By physical Plancherel and energy,
||L_ang,u(v_Q)||₂ ≤ C√(E0 λ) Q²||v_Q||₂.
Output annuli have finite overlap. Multiplying by output |k|^(j−1), including j=0, then summing in ℓ² with input shell orthogonality yields
||L_ang,u(v)||_{Ḣ^(j−1)} ≤ C_j√(E0 λ)||v||_{Ḣ^(j+1)}, j=0..5.
All output-to-input annulus comparability constants are fixed. No high-frequency cutoff. The relative form at order j is bounded by C_j√(E0 λ)||∇^(j+1)v||² by Fourier Cauchy.

Choose the original λ smaller if necessary, so both L_A and L_ang individually consume ≤ν/8 of ordinary reference diffusion at each j, while ε for L_S ensures ≤ν/8. Changing λ rebuilds the exact ledger; it does not add a different partition's debit. Remaining ordinary reference diffusion ≥5ν/8 supports all previous commutator and forcing Young estimates with adjusted finite constants; no use of geometric K reserves. Include L_ang,u(v) in the affine reference from the preceding proof; include L_ang,u(w) in the difference equation. F_rem is now the exact complement after removing L_ang,u(u). Earlier endpoint smoothing, homogeneous derivative bounds, gradient clock and all b-containing pressure/turn estimates persist because the added operator has exactly the same relative form order as the earlier two. Measurable time masks pose no further issue beyond the prior coercive linear construction. This is a delayed response estimate for actual forcing, not a static support claim about w.

Open: direct residual still includes nonangular, non-safe high interactions and very low outputs not already removed by remote wedge or other masks. The pressure sector outside the joint angular/null and earlier wedges, and comparable recent high-gradient and turning contributions, still lack a universal signed time cap. A greater proportion of closed frequency geometry does not establish uniform closure; no empirical percentage of interactions is inferred. No DNS, finite-grid extrapolation or global regularity claim.

## L. Complementary very-low-output HH direct forcing, exponent 2/3

Independent NEMESIS derivation. After all previous direct-source masks (including K above), orient |p|≤|q|, q in shell Q=2^n λ, n≥0, and select |k|≤Kmax(Q)=λ^(1/3)Q^(2/3). Use the same symmetric stress exact linear operator L_low,u(v), including both orientations at v=u. No angular or small amplitude assumption. For each q shell, Fourier Cauchy pointwise gives stress amplitude ≤C√E0||v_Q||₂, and divergence adds |k|; restrict to output shell K=2^mλ, m∈Z, K≤Kmax. Its L² volume factor K^(3/2) gives
||P_K L_low,u(v_Q)||_{Ḣ^(j−1)} ≤ C_j√E0 K^(j+3/2)||v_Q||₂.
Relative to √(E0 λ) Q^(j+1)||v_Q||₂ this equals (K/Q)^j(K/Kmax)^(3/2)≤2^(3m/2−n), since K≤Kmax≤Q and j≥0. The dyadic matrix 1_{m≤2n/3}2^(3m/2−n) has both bounded row sums (n≥max(0,ceil(3m/2)), sum geometric 2^−n) and column sums (m≤floor(2n/3), sum geometric 2^(3m/2)); thus discrete Schur bounds its ℓ² operator uniformly over all n≥0,m∈Z. A shell straddling cutoff only reduces pointwise Cauchy. Summing produces
||L_low,u(v)||_{Ḣ^(j−1)} ≤ C_j√(E0 λ)||v||_{Ḣ^(j+1)}, j=0..5.
This includes arbitrarily small output, unlike K, and an infinite family of remote HH output transfers with cutoff depending on the input. Previous F_far mask overlaps in some places; exact subtraction leaves only the complementary set. Choose λ small enough that all three E-dependent operators (G,K,L) separately consume at most ν/8, safe-shell operator another ν/8. ≥ν/2 ordinary reference diffusion remains for smoothing, forcing and commutator estimates. Include L_low,u(v) and L_low,u(w) in the exact reference/difference, subtract L_low,u(u) from F_rem. All earlier lag/gradient/pressure clocks survive with changed constants, no extra geometric reserve. The statement of the open complement in K is correspondingly narrowed by this disjoint sector. Still no global estimate on the final recent HH complement.
