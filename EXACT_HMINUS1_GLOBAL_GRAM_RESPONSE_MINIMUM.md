# Exact global scalar response minimum under simultaneous orthogonal Gram constraints

Status PROVED optimization of necessary scalar constraints; OPEN dynamic cumulative source. This supplements EXACT_HMINUS1_SHARP_ORTHOGONAL_COMPLEMENT.md. Do not equate relaxed scalar feasibility to an actual NS field.

For K>1, let k0=K+4, π=K+χ, L≥0 an upper bound on the actual Gram storage (or use L_actual), ζ≥0 actual relative L² variance. Put d=−δ. The simultaneous proven constraints are η≥d²/[2(K−1)] and η≤L−(π−d)²/2. Define A_d and B_d respectively as these two endpoints. Feasible d must obey the exact square decomposition
 A_d+(π−d)²/2 = π²/(2K) + K/[2(K−1)]·(d−π(K−1)/K)².
Thus feasibility implies |π|≤√(2KL), precisely recovering the corresponding spectral Bessel scale when L≤C_H√(Kr). The feasible interval J has center π(K−1)/K and radius √[2(K−1)/K·(L−π²/(2K))]. Negative radicand means scalar incompatibility, no actual field. At zero radius, evaluate that single point.

Reaction R=(k0−d)η+ζ+d²/2 is affine in η. Therefore for fixed d∈J its exact minimum over η∈[A_d,B_d] is
 f_−(d)=ζ+d²/2+(k0−d)d²/[2(K−1)] for d≤k0,
 f_+(d)=ζ+d²/2−(d−k0)[L−(π−d)²/2] for d≥k0.
Both pieces agree exactly at d=k0. No minimization over independent unconstrained η,δ was used.

Compute the global minimum by taking the smallest of the values at all endpoints of J∩(-∞,k0] and J∩[k0,∞) and interior stationary candidates retained in their respective intervals:
 - for f_−: d=0 and d=2(2K+3)/3, from f_−'=d[(2K+3)−3d/2]/(K−1);
 - for f_+: real roots of 3d²+2(1−2π−k0)d+π²+2k0π−2L=0.
Skip empty intervals. Endpoints and stationary candidates suffice by compactness, continuity and Fermat's rule. This includes all equality cases, tangent minima and χ of either sign. No assumption of positive δ or χ. K=1 degeneracy is treated separately: δ=0, η≥0, reaction (K+4)η+ζ≥0, so no division. No positive-energy finite-energy R³ nonzero field has K exactly one, but the limit need not be excluded from a uniform audit.

The actual response obeys R≥f_min; the exact optimal adverse bound under these constraints alone is (-f_min)_+. Positivity outside this set is a valid improved selector without requiring a separate threshold inequality. Sharpness within this relaxed feasible domain says nothing about attainable full NS dynamics; ζ and η can have further physical coupling. The scalar response only appears in the already-owned centered H^-1 law. Projected pressure/mixed forcing and strain transport still require a uniform signed history bound, with no reuse of any prior damping, J_E/A, or reserved ¾D3. GLOBAL REGULARITY — OPEN.
