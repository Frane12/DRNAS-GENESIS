# YOYO — coupled all-phase turnover of production and dissipation

23 Dec 2026. Follow-up to 09e706d4d08e9946fb651925c38f8a35e52f2001. Establishes a genuine additional coupled-rate estimate on the same full unforced R³ flow, with no B-stock/record reserve spending. Also gives precise limitations of the estimate. No new proof of regularity.

## Notation and already proved clock
Smooth solution on its interval of existence (no assumption of continuation past it), ν>0, E=||u||₂²/2, Z=||ω||₂²/2, d=||∇ω||₂², D=νd, L=||Δω||₂², P=∫ω·Sω, H=P-D=Z′, R=P/D. M(t)=sup_{s≤t} Z(s), d₀>0 fixed. For nontrivial finite-energy smooth datum, work where Z,D are positive; zero datum is trivial.

Previous all-phase theorem:
D′+(ν²/2)L≤Cν^-2 Z D^(4/3);
∫₀ᵀ (|D′|+ν² L)/(D+d₀)^(4/3) dt ≤ C(ν,E₀,d₀).
This is independent of T, records, highest Z and number of waves before T. The original energy clock ∫ Z dt ≤ E₀/(2ν) is used.

## Full P′, including actual pressure

Use previous exact P′=||Sω||₂²−∫ω·H_pω−2νX−4νY (H_p=∇²p, X=∫Σ_j∂jω·S∂jω, Y=∫Σ_j∂jω·∂jS ω). No pressure sign is imposed.

Poisson and Riesz transforms, −Δp=tr((∇u)²), imply ||H_p||₂≤C||∇u||₄²≤C||ω||₄² (Biot–Savart). Consequently
||Sω||₂²+|∫ω·H_pω| ≤ C||ω||₄⁴ ≤ C Z^(1/2)d^(3/2).
Also |X|+|Y|≤C||ω||₃||∇ω||₃²≤C Z^(1/4)d^(3/4)L^(1/2), using Riesz bounds for S and ∇S. Young gives
|P′|≤C [ν² L+Z^(1/2)d^(3/2)].
This is the full coupled derivative evaluated on one actual solution, not a projected RHS or separately assigned pressure.

Split by D≥Kν^-3 Z³ equivalently d≥Kν^-4 Z³. There L≥d²/(2Z) implies Z^(1/2)d^(3/2)≤C_K ν²L. On the complement d^(1/6)≤K^(1/6)ν^-2/3 Z^(1/2), so
Z^(1/2)d^(3/2)≤K^(1/6)ν^-2 Z D^(4/3).
Thus the **unconditional full-space pointwise estimate**
|P′|≤C₁ν² L+C₂ν^-2 Z D^(4/3)
holds in all phases. Divide by (D+d₀)^(4/3) and integrate using previous exact clock and energy. In particular
**∫₀ᵀ (|P′|+|D′|)/(D+d₀)^(4/3) dt≤C(ν,E₀,d₀),**
uniformly on the smooth existence interval. Also ∫ |H′|/(D+d₀)^(4/3) is bounded by the same joint rate integral. This is a true all-wave weighted total variation of both physical stocks, including arbitrary sign changes, with actual pressure bounded from its source. Use the already proved L-clock once as a bound on the joint rate; do not treat it as added dissipation available to pay the previous B-stock.

## Exact coupled ratio corollaries (not only denominator)

R′=P′/D−R D′/D. On advancing enstrophy records (Z=M≥Z₀, H>0), D≥2νZ²/E₀ and D≤Cν^-3Z³ by Cauchy and stretching P≤Cν^-3/4 Z^3/4 D^3/4. Choose 0<d₀≤2νZ₀²/E₀. Hence D^(-4/3)≤2^(4/3)(D+d₀)^(-4/3) there, and
D^(1/3)/Z ≤ Cν^-1,
|R|D^(1/3)/Z = P D^(-2/3)/Z ≤ Cν^-3/4 Z^(-1/4)D^(1/12)≤Cν^-1.
Therefore
**∫_rec |R′|/Z dt ≤ Cν^-1 ∫_rec (|P′|+|D′|)/D^(4/3) dt < ∞,**
uniformly through arbitrary recharges and advancing record intervals. This pays both numerator and denominator contributions, not just an unsigned ratio change.

On all phases with D≥d₀, use |P|≤Cν^-3/4 Z^3/4 D^3/4 and Z≤(E₀ D/(2ν))^1/2 to obtain |R|≤C E₀^3/8 ν^-9/8 D^1/8. Therefore
D^(-11/24)|R′| ≤ D^(-35/24)|P′| + C E₀^3/8 ν^-9/8 D^(-4/3)|D′|,
and D^(-35/24)≤d₀^(-1/8)D^(-4/3) there. This uniformly controls ∫ D^-11/24 |R′| over D≥d₀. For R≥1, |(log R)′|≤(|P′|+|D′|)/D, so ∫_{H≥0,D≥d₀} D^-1/3 |(log R)′| also finite. These are separate equivalent or subordinate consequences; not additive new reserve spending.

On disjoint intervals entirely in the advancing-record set with ratio changes at least η_i and Z≤M_i throughout each interval, the weighted variation gives Σ_i η_i/M_i ≤ C. At fixed bounded level this bounds the count of fixed-size changes. At successively increasing levels it does not exclude geometric growth. Similarly the all-phase rate bound controls weighted turnover of H=P-D but no unweighted action follows.

## Strong actual physical limitation (NEMESIS)

Fix ν>0 and any smooth compact divergence-free positive-P seed U_init, normalized to given E₀ by amplitude. Smooth Euler solution U_E exists on a fixed sufficiently short [0,T] with P_E bounded positive and Z_E,d_E bounded positive; choose T by continuity at t=0. Let U_κ be the unforced NS solution with viscosity κ and this same initial datum. Standard local smooth Euler/NS uniform H^m energy estimates for high m on a common short interval, and the difference equation energy estimate (forcing κΔU_E bounded in the required lower H^s norm, Gronwall), give U_κ→U_E strongly in sufficiently high norm as κ↓0; P,d and their first θ derivatives remain bounded. This is a short smooth-time inviscid-limit argument on R³, not arbitrary-time inviscid convergence.

Define actual NS with physical viscosity ν:
u_λ(x,t)=λ^(3/2) U_κ(λx,θ), θ=λ^(5/2)t, κ=ν λ^-1/2.
Initial physical energy E_λ(0)=E₀ exactly; initial enstrophy Z_λ(0)=λ²Z_init and higher norms vary. Physical scalings on interval 0≤t≤T λ^-5/2:
Z=λ² Z_κ, P=λ^(9/2)P_κ, D=ν λ⁴ d_κ, H=λ^(9/2)(P_κ−κ d_κ), R=λ^1/2 P_κ/(ν d_κ).
For λ large H>0 throughout, so entire interval is advancing records. Log(Z_end/Z_initial)=log(Z_κ(T)/Z_init)≥c_T>0. Yet P′=O(λ⁷), D′=O(λ^(13/2)), R′=O(λ³), D≳λ⁴ and Z≳λ², hence
∫ (|P′|+|D′|)/(D+d₀)^(4/3) dt = O(λ^(-5/6)),
∫_rec |R′|/Z dt = O(λ^(-3/2)),
and ∫ Zdt = O(λ^-1/2).
These weighted debits vanish across fixed-energy data as the actual log record gain stays nontrivial. The original record action using F=H/Z² and dτ=Zdt satisfies ∫_rec F²dτ ≍ λ^1/2, from positive P_E, bounded Z_κ, positive T. Thus no uniform positive cost for a fixed-size record, or direct uniform unweighted action bound using only these debits and E₀,ν. This family changes initial Z₀ and full-data norms; it is NOT a counterexample to per-full-data cumulative bounds or a fixed trajectory with infinitely many advancing records. No extra heat spent. The scalar illustrative compatibility Z′=aZ³,D=bZ³,P=(a+b)Z³ (constant R>1), L=cZ⁵ also obeys the weighted rate scales while logZ diverges, with suitable coefficients and energy positivity; it is NOT a PDE solution and is not promoted to evidence of singularity.

## Why this clock cannot simply pay the actual B-stock remainder

q=1/2 endpoint active clip K_B=c₀ M^-3/2 ||Sω||₃>δ. Hölder gives K_B≤C M^-3/2 d, so active clip requires d ≳ M^(3/2) (constants fixed by data and δ). For full instantaneous velocity the generic viscous term C=Σ∂jω·∇∂j u obeys ||C||₃≤C||∇ω||₆||∇²u||₆≤C L. Its unweighted-in-time B-stock debit is at most C M^-3/2 L when the W^(2/3) coefficient cancels by Hölder. Against the new integrable L/(D+d₀)^(4/3), this has extra factor M^-3/2(D+d₀)^(4/3), which is already of order at least M^1/2 on clip, and of order M^(5/2) at D∼M³. Standard NS dilation u_λ=λu(λx,λ²t) likewise gives λ^-1 for the weighted L clock and λ^(3/2) for the corresponding generic direct B-stock time debit with fixed coefficient normalization. The recent B-source also requires the actual recent L clock, not assumed automatically from full L. So no direct absolute-value transfer of the new clock to generic comparable HH; a deep low-D sector where factor is bounded is eventually already inactive under the fixed clip. A signed mechanism or finer structural bound is still needed. This is an obstruction to this estimation route, not a same-data counterexample.

Independent proof audit verified each GN/Riesz, cutoff, ν exponent, and record/all-phase ratio estimate. Independent NEMESIS derived the physical scaling limitation and scalar compatibility check. No new proof-bearing closure of the generic actual B-stock residual and no claim that global regularity is established.
