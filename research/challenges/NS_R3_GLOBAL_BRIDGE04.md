# Direct continuation and switching between two source estimates

Research handoff for #291. This calculation starts from the local identity at #293 (03fa44480aad55669051fe2fea0a88626d8c2f31) and the December 6 K-POTENTIAL functional with threshold 32/9. Independent continuum review is pending. The universal a priori estimate remains open.

Fix one smooth, sufficiently decaying solution of the unforced, incompressible three-dimensional Navier–Stokes equations on R³, viscosity ν>0, and a regular starting time s<T. Assume the usual finite-energy and smooth Sobolev bounds on compact regular prefixes. All integrals use physical time. Write q=|curl u|, ξ=ω/q off the zero set, S=sym ∇u, Z=∫q², E₀=‖u₀‖₂²>0. The energy identity gives 2ν∫Z≤E₀. Fix Λ>0 and a volume v₀>0. Use f(q)=q²/(2√Λ) up to Λ and (2/3)q^(3/2)−Λ^(3/2)/6 above it. Write W=∫f and m=qf′. At ω=0 use the quadratic composition in ω. At Λ the first derivative is continuous and ∇q=0 almost everywhere on the level set.

## Concentration implies a direct global bound on W

Put G=m ξᵀSξ−νf″|∇q|²−νm|∇ξ|² and A=1_{q>Λ}(G)₊. Integration of the local identity gives W′=∫G on every smooth prefix. On q≤Λ the positive production integrates to at most √Λ∫q|S|≤√Λ Z, by Cauchy–Schwarz and ‖S‖₂≤‖∇u‖₂=√Z. Both dissipations stay inside the high-region signed source.

Write B(t)=sup_{|E|≤v₀}∫_E A, c=v₀ f(Λ)=v₀Λ^(3/2)/2 and Y=W+c. If b=B/v₀, the set {A>b} has volume at most v₀. Otherwise, nonatomicity produces a subset of volume v₀ with integral strictly exceeding B. Thus ∫(A−b)₊≤B (also when B=0). A is supported where f≥f(Λ). It follows that

    ∫A ≤ B + b |{q>Λ}| ≤ B + (B/c)W,
    W′ ≤ √Λ Z + (B/c)Y.

These inequalities hold for all regular prefixes for which the source identity holds almost everywhere. No uniform bound on the high-set volume is assumed. Integrability of B on (s,T) bounds Y there by Gronwall, directly and uniformly up to T.

For completeness, split ω at Λ. The low part has squared L² norm at most 2√Λ W. The high part has (3/2)-power integral at most 2W. Whole-space Biot–Savart and Hardy–Littlewood–Sobolev give u=u_low+u_high with bounded L⁶ and L³ norms respectively when W is bounded. For any fixed speed d>0, |{|u|>d}|≤E₀/d². Hölder gives ‖u_low‖_{L³(|u|>d)}≤(E₀/d²)^(1/6)‖u_low‖₆, and ∫_{|u|≤d}|u|³≤dE₀. Hence the full velocity is uniformly L³. The endpoint theorem of Escauriaza, Seregin and Šverák (Russ. Math. Surveys 58, 2003, DOI 10.1070/RM2003v058n02ABEH000609) gives continuation across a hypothetical first finite T. This route bypasses the speed-doubling implications of #289 and #292.

## Switching estimates on the same scalar W

Use the K-POTENTIAL definitions: α=qf″/f′, k=|∇ξ|, H=α(div ξ)ξ−(ξ·∇)ξ, v=(u·H)₊/k (zero at qk=0). Define V=v²1_{v>ν√(Z/E₀), v>νk/2}, K=ν⁻²‖(4π|x|)⁻¹*V‖∞, R=∫f″|∇q|². Integration by parts using div ω=0 gives ∫m ξᵀSξ=∫m u·H. On the low-speed set, vk−νk²≤νZ/(4E₀). The high inactive contribution is nonpositive. On the active set, vk−νk²≤v²/(4ν). Thus m≤2f and the Newton form inequality ∫Vg²≤ν²K∫|∇g|² give

    W′ ≤ [νZ/(2E₀)] W − ν(1−9K/32)R.

Indeed |∇√m|²/f″|∇q|² has coefficient 1 on the low branch and 9/8 on the high branch, where the ratio is understood coefficientwise. The Newton form estimate follows by testing −Δp=V against g²/(p+ε), p=(4π|x|)⁻¹*V, then completing the square and using truncation. Since √m is continuous and piecewise locally Lipschitz in q, its weak derivative has no surface measure at Λ.

Let D_K=ν(9K/32−1)₊R/Y and D_A=B/c. At each regular time,
    
    (log Y)′ ≤ max(√Λ/c, ν/(2E₀)) Z + min(D_A, D_K).

Consequently ∫_s^T min(D_A,D_K)dt<∞ suffices for continuation. Both rates are evaluated on the same actual trajectory. The estimate allows a different effective bound at different times and makes no pointwise comparison between A and V. Proving this joint integral finite from the equations for every admissible datum remains open. Weighted excess uses Y=W+c exactly as defined above.

## Adversarial checks and scope

On a ball take u=((-ax−Ωy)/2,(Ωx−ay)/2,az), a>0 and Ω>Λ. Realize this as smooth compactly supported solenoidal initial data by taking curl of χ(u×x)/3 with χ=1 near the ball. There ω=Ωe₃, both dissipations vanish initially, and A=aΩ^(3/2)>0 while k=0 and V=0 locally. These are admissible initial data of a genuine local solution. The construction rules out estimating A pointwise by a constant multiple of that local K density. It says nothing about the sign or size of the global Newton potential or later singularity.

A separate alternating scalar example allows both individual bad integrals to diverge while their pointwise minimum is zero. It illustrates the quantifiers only. The accompanying exact checks test finite arithmetic and the polynomial identities of the local datum. Neither the finite checks nor an ORCH25 admission prove the universal PDE premise.
