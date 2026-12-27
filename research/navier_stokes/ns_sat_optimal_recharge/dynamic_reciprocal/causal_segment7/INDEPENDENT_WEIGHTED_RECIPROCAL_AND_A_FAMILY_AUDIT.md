# Independent weighted reciprocal clock and a-family audit

## DOKAZANO: norms and constants

Work on a nonzero smooth finite-energy unforced NS solution on R³, on every compact subinterval of its strong lifespan, with raw U=||u||², Z=||ω||², A=||∇ω||², P=〈ω,Sω〉, s=log(U0/U), ds=2νZ/U dt, K=UA/Z²≥1, r=UZ/ν⁴, π=UP/(νZ²), χ=π−K. Exact U_s=−U, r_s=r(χ−1). All arguments concern positive U,Z before a possible terminal time; no positive terminal lower bound and no upper K bound is assumed.

Let G=∇L^{-1}ω, L=−Δ, q=Sω=div(u⊗ω), C=〈L^{-1}ω,q〉=−〈G,u⊗ω〉, x=C/(νZ), y=(−x)_+. Then ||∇G||²=Z and ||G||₆≤C_S√Z by vector Sobolev. Interpolation gives ||u||₃≤C_S^{1/2}U^{1/4}Z^{1/4}; ||ω||₂=√Z. Thus |x|≤C_x r^{1/4}, C_x=C_S^{3/2}. In fact C_S can be replaced by C_sol from the independent solenoidal gap audit: each vector ∂_j L^{-1}ω is divergence-free, and Minkowski on sums of vector squares yields the matrix Sobolev bound with C_sol. No K factor is needed.

Hölder and ||S||²=Z/2 give |P|≤sqrt(Z/2)||ω||₄²≤(C_S^{3/2}/sqrt(2))Z^{3/4}A^{3/4}. Therefore |π|≤C_P r^{1/4}K^{3/4}, C_P=C_S^{3/2}/sqrt(2), again C_sol permitted. For any λ∈(0,1), optimized scalar Young gives π≤λK+D_λ r with D_λ=27 C_P⁴/(256 λ³); in particular D=D_{1/2}=27 C_P⁴/32. This follows by maximizing C_P t^{3/4}−λt over t≥0, not by spending any viscous square.

## DOKAZANO: exact clipped reciprocal clock

Define f=1/max(r,1), locally absolutely continuous. For r>1, f_s=(K+1−π)/r≥K/(2r)−D. On r<1, f_s=0. On {r=1}, r_s=0 for almost every such s (the AC level-set derivative property), giving χ=1, π=K+1; the same Young bound yields K/2−D≤−1 there. Consequently globally a.e.
  f_s ≥ 1_{r≥1}(K/(2r)−D).
With w(s)=U(s)^ε=U0^ε exp(−εs), ε>0, exact integration by parts on any finite clock interval [0,S]:
  ∫w f_s = w(S)f(S)−w(0)f(0)+ε∫w f ≤ U0^ε(1−f(0)).
It follows that
  ∫_{0}^{S} 1_{r≥1} w K/r ds ≤ 2 U0^ε [1−f(0)+D/ε].
No reset, episode counting, or terminal assumption occurs. The bound is uniform as S approaches any finite or infinite terminal clock, by monotone convergence of the nonnegative integrand. For arbitrary λ the corresponding bound is U0^ε[1−f(0)+D_λ/ε]/(1−λ). If the terminal clock is finite, the same computation applies to w=1 and gives ∫_{r≥1}K/r≤2[1−f(0)+D S]; an infinite s endpoint does not admit that replacement.

The previous Gram inequality η+x²/2≤C_H√(Kr) gives yη/r^{5/4}≤C_x C_H√(K/r). By weighted Cauchy and ∫_0^S w≤U0^ε/ε,
  ∫_{r≥1} U^ε yη/r^{5/4} ds
    ≤ C_x C_H U0^ε sqrt(2[1−f(0)+D/ε]/ε).
This is a genuine uniform fixed-data weighted inequality, and all larger powers of r in its denominator are covered on r≥1. No universal improvement to the exponent 5/4 follows from these estimates alone. In particular no unweighted integral on an infinite log-energy clock is implied. The prefactor U^ε can vanish near terminal energy extinction and cannot be removed.

## DOKAZANO: exact signed a-family and sharper adverse clock

In the x<0 sector put y=−x>0 and retain all nonnegative terms in the supplied exact expression
  R_a = ζ+ 1/2(π−(a−1)y)²+3η+a(4−a)y²/2+y[(a−1)η−ay²/2].
For a>1, regrouping is exact:
  R_a = ζ+1/2(π−(a−1)y)²+[3+(a−1)y]η−(a/2)(y+a−4)y².
Consequently a strict negative R_a requires y+a−4>0 and the exact strict inequality
  η < [(a/2)(y+a−4)y²−ζ−(π−(a−1)y)²/2]/[3+(a−1)y].
The complementary nonstrict inequality is exactly favorable, including equality, and is stronger than discarding the two squares. If the numerator is nonpositive the whole sector is favorable.

A simpler y-uniform sufficient selector is η≥q(a)y², q(a)=max{a/[2(a−1)],a(a−4)/6}. Indeed [a(y+a−4)/2]/[3+(a−1)y] lies between its endpoint values y=0 and y→∞ (its derivative sign is constant). The first value in max strictly decreases for a>1, the second is nonpositive through 4 and strictly increases beyond 4. Their positive crossing solves (a−1)(a−4)=3, hence a*=(5+sqrt(21))/2 uniquely minimizes q(a), q*=a*/[2(a*−1)]. This is the optimum of this particular universal ratio selector, not necessarily of the full physical signed expression with ζ and π constrained.

Keep the additional exact constraints δ=x−π=−(π+y), δ²≤2(K−1)η, η+y²/2≤C_H√(Kr). The square satisfies
  (π−(a−1)y)² ≥ [a y−sqrt(2(K−1)η)]_+²
by minimizing over π∈[−y−sqrt(2(K−1)η),−y+sqrt(2(K−1)η)]. On χ>1 also intersect with π>K+1 (use closure π≥K+1 for a safe lower bound), so the minimum is the squared distance of (a−1)y to that interval; if empty the sector is impossible. This retains covariance before any absolute estimate. No feasibility of saturating these simultaneous restrictions is assumed.

For a=2,
  R_2=ζ+(π−y)²/2+(3+y)η+(2−y)y².
Thus R_2<0 implies y>2 and η<[(y−2)/(y+3)]y²<y². The inequality η<y² is ONLY a necessary mask property, not true generally. On this actual strictly adverse sector,
  yη/r^{3/4} ≤ y³/r^{3/4} ≤ C_x³.
Therefore ∫_{R_2<0} U^ε yη/r^{3/4} ds ≤ C_x³ U0^ε/ε. More generally R_a<0 implies η<q(a)y², hence the same bound times q(a); this needs no r≥1. For finite terminal s the unweighted adverse integral is ≤q(a)C_x³ S. It cannot be made unweighted on infinite s from this fact. The same 3/4 bound holds on the defined submask η<y² irrespective of sign of R_2.

## OTVORENO (scope)

These clocks are deductions from the original energy and enstrophy identities, Hölder/Sobolev, Gram covariance and the supplied signed a-family algebra. They require no new debit of J_E/A, do not use ¾D3, and do not assume eventual exit from the adverse sector. They do not prove that the weights in the actual unresolved cumulative source match U^ε r^{-5/4} (global) or U^ε r^{-3/4} (adverse). In particular weighted cost is not unweighted control, and optimizing a does not remove projected pressure/strain and moving-mask terms. Global regularity remains open.
