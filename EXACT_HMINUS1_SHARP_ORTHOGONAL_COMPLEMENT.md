# Sharp centered H^-1 scalar complement from simultaneous Gram constraints

Status: PROVED algebraic physical-sector selectors; OPEN global signed source. No J_E/A or D3 expenditure.

Raw U=||u||²,Z=||ω||²,A=||∇ω||²,c=Z/U,K=UA/Z²,r=UZ/ν⁴, d0=U²/(2ν²Z³), d_H=cd0. q=Sω, p_e=P/Z, v=q-p_eω, C=<L^(-1)ω,q>, β=(C-p_eU)/U, w=v-βω, H=∇L^(-1)w, G=∇L^(-1)ω. Let δ=β/(νc), η=d_H||H||², ζ=d0||v||², π=p_e/(νc)=K+χ, L_actual=d_H||∇L^(-1)q||². On any nonzero smooth prefix, H⊥G and G1=∇ω-cG⊥G. Since <H,G1>=<w,ω>=−βZ, ||G1||²=(K−1)Z²/U, Cauchy gives
δ²≤2(K−1)η.
Together with exact L_actual=η+(π+δ)²/2 and prior L_actual≤L=C_H√(Kr), we have two simultaneous orthogonal constraints. These hold regardless of χ sign (no active-mask assumption needed). They are not independent sources.

The normalized full-history H^-1 reaction before dividing any sign is
R=(K+4+δ)η+ζ+δ²/2.
With Θ=r³η the exact equation is
Θ_s+r³R=r³(d0/ν)(<H,F_perp>+<HS,H>),
s=log(U0/U), F shared projected pressure/mixed tensor as earlier. Thus genuine R≥0 sectors are favorable only for this owned scalar reaction, not automatically for the signed α source or projected tensor forcing.

## First sharp threshold

Write k0=K+4 and K>1. If δ≥−k0, R≥0. Otherwise d=−δ>k0, and R<0 requires
η>(d²/2+ζ)/(d−k0), η≥d²/[2(K−1)].
For ζ=0 the two lower bounds meet at d0*=k0+K−1=2K+3. Before d0* the first is larger and strictly decreasing (its unconstrained minimum is at 2k0>d0*); after d0* the second is larger and strictly increasing. At equality the response is zero, so
η≤(2K+3)²/[2(K−1)]=2(K+4)+25/[2(K−1)]
is sufficient for R≥0 for every feasible δ and ζ≥0. This strictly improves the earlier 2(K+4) threshold. It is the exact universal threshold for these relaxed constraints at ζ=0; sharpness as a field construction is not asserted. At K=1, constraint forces δ=0 and R=(5)η+ζ≥0; in nonzero finite-energy R³ K=1 itself is impossible by Fourier sphere support of measure zero. At η=0 we likewise have δ=0. No singular division is used in those edge cases.

## Exact fixed-η joint interval

For K>1 and 0≤η≤L, the feasible δ interval is [l,h] with
l=max(−sqrt(2(K−1)η),−π−sqrt(2(L−η))),
h=min(+sqrt(2(K−1)η),−π+sqrt(2(L−η))).
If l>h the proposed scalars are inconsistent; actual fields cannot lie there. Otherwise δ_*=min(h,max(l,−η)) is the minimizer of (δ+η)². Hence the sharp lower response under these simultaneous constraints is
R_min=(k0 η−η²/2)+ζ+(δ_*+η)²/2.
This expression applies for either sign of π. It may be used directly, with measured ζ and exact L_actual instead of its upper estimate. The deficit bound is (-R_min)_+. Strictly less than zero admits only scalar feasibility, not dynamic realizability.

## Exact global Gram threshold for fixed ζ

For d>k0 define
A_d=d²/[2(K−1)], B_d=(d²/2+ζ)/(d−k0), M_d=max(A_d,B_d)+(π−d)²/2.
R<0 requires L≥inf M_d. Strict L<inf M_d guarantees R≥0. At equality, if the only minimizing d falls in B_d≥A_d, strict η>B_d excludes adverse sign, but if A_d>B_d and a minimizing d is allowed, adverse scalar sign may remain. This boundary cannot be silently closed. The fixed-η formula handles it exactly.

A unique crossing d_cross≥d0* solves d²(d−d0*)=2(K−1)ζ. For k0<d≤d_cross, B_d is dominant. For d≥d_cross, A_d is dominant. On the first branch, B_d+(π−d)²/2 is strictly convex, diverges at k0; its unique unconstrained minimum is y=d−k0>0 solving
2 y³+2(k0−π+1/2)y²−(k0²+2ζ)=0.
Clamp d=k0+y to ≤d_cross. In the second branch, A_d+(π−d)²/2 is a strictly convex quadratic with optimum d=π(K−1)/K; clamp to ≥d_cross. The global threshold is the smaller of the two attained values. This solves the simultaneous scalar optimization without sign assumptions on π and with actual ζ. For ζ=0 d_cross=d0*. For global minimization the first expression diverges at k0 and the second at infinity; thus both minimizing values are attained. The feasibility inequality uses non-strict Gram endpoints but the adverse sign condition is strictly η>B_d.

For fixed ζ alone the η-threshold may also be sharpened by minimizing max(A_d,B_d) in d, using d_B=k0+sqrt(k0²+2ζ) and the crossover. At ζ≥0 one has d_cross<d_B: evaluate d_B²(d_B−d0*)−2(K−1)ζ using 2ζ=d_B²−2k0d_B, giving d_B[(d_B−(K−1))²?] or directly d_B[d_B²−(k0+2(K−1))d_B+2k0(K−1)], equal d_B(d_B−k0)(d_B−2(K−1)), strictly positive since d_B≥2k0>2(K−1). Thus B_d decreases up to crossing and A_d increases thereafter; η≤d_cross²/[2(K−1)] suffices. At crossing R=0 and strict adverse is excluded. (The displayed factorization is the exact final evaluation, not a separate square identity.)

## Physical interpretation and limit

These are truly narrower necessary conditions for adverse H^-1 scalar reaction, derived from actual projection orthogonality rather than independent interval estimates. However, the remaining signed tensor and transport terms <H,F_perp>+<HS,H> are still unbounded cumulatively by the known budgets; the applicable α feedback requires additional causal control on one fixed history. The new selector does not establish an energy floor, K bound, or universal sign of commutator. It cannot be counted concurrently with a prior allocation of the same ζ+δ²/2 damping. The full J_E/A and 3D3/4 remain untouched. GLOBAL REGULARITY — OPEN.
