# DRNAS — zajednička analitička ograda proizvoljnih prostornih zona, puni tlak
31.12.2026. **GLOBAL REGULARITY — OPEN.** Follow-up to [MID-ZONES-ADJOINT](MIDDLE_CORE_SPATIAL_DONOR_EXACT_RK3_ADJOINT.md). We establish a zone-count-independent finite stress-source price, and a direct full-force thermal-rate price which is o(log(1+ρ)) at the SAME signed record weight, even for an arbitrary fixed countable material partition. The signed gain transfer remains OPEN. This corrects the temptation to regard negative stress-interface interference as physical dissipation. Protected ¾D₃ untouched. No new numerical run.

## 1. Fixed same-history partition, no arbitrary independent fluid
Consider one smooth unforced R³ NS evolution on [a,T), ν>0, E=||u||₂²/2, Z=||ω||₂²/2=||∇u||₂²/2, E′=−2νZ. Define F=−Π div(u⊗u)=−u·∇u−∇p and current old/fresh window and mid projector P_mid(t) exactly as in MID-RENEWAL. In particular k in its support lies between a positive fixed k_min and M_+(t)≤C_data(1+Z(t)/Z_ref)≤C_data e^ρ, where ρ=log(Z_R/Z(a)), Z_R=max Z along the actual history.

Let {χ_i(v,x)} be ANY fixed finite or countable family of measurable nonnegative spatial markers, Σ_i χ_i=1 a.e., on the SAME full history. They may change with physical time and may be the actual transported labels. They are fixed as a family over the history, not chosen differently for each analysis endpoint. No derivative or uniform bound on ∇χ_i is assumed for the source estimates below. Define two exact source allocations:
    F_i^s = −Π div(χ_i u⊗u),       F_i^d = Π(χ_i F).
Their sums are F in distributions. Both pressure projections are full. For smooth χ the interface difference remains exactly
    F_i^s−F_i^d=−Π[(u⊗u+pI)∇χ_i].
The direct split includes the actual projected force BEFORE spatial labeling; do not identify it with a split retaining only raw transport. Localized sources are not independent NS fields. For each type X=s,d, define the actual response
    f_i^X(t)=P_mid(t)∫_(s(t))^t e^(ν(t−v)Δ) F_i^X(v)dv.
Every partial union is similarly defined; f=Σ_i f_i^X by linearity. On finite smooth prefixes this holds in the admitted band L², since χ_i sums monotonically to 1 and the spatial stress or direct force belongs to the source norms used below. The fixed positive lower and finite upper band edges suffice for Duhamel convergence. Negative terms in R_fresh are still global.

## 2. Arbitrarily many stress zones: one finite price, independent of their count
The ordinary-energy source estimate gives
    ||Λ^(−3/2)F_i^s||₂ ≤ C||χ_i u⊗u||_(3/2).
With T=u⊗u, nonnegative χ_i summing to one, p=3/2,
    Σ_i ||χ_i T||_p² = Σ_i (∫χ_i^p|T|^p)^(2/p)
         ≤ (Σ_i∫χ_i^p|T|^p)^(2/p) ≤ ||T||_p².
This uses 2/p≥1, χ_i^p≤χ_i, not an assumption that their Fourier transforms are orthogonal. By the same Sobolev/interpolation estimate as before,
    Σ_i∫_a^T ||Λ^(−3/2)F_i^s||₂² dv
       ≤ C∫||u||₃⁴ ≤ C∫ E Z ≤ C E(a)²/ν.             (1)
For countable sums all nonnegative exchanges justified by Tonelli. The constant does not grow with the number of zones, and no interface gradient was estimated.

Use the actual response heat norm already established in MID-LEVERAGE:
    g_i=hat(Λ f_i),    D(k,t)=(1−e^(−2νk²(t−s)))/(2ν),
    Q_i^X(t)=∫_(mid(t)) ν k² k^(−3) |g_i|²/D.
For any source, the weighted Cauchy estimate proved there is
    |g_i|²/D ≤ 2∫_s^t e^(−νk²(t−v)) |Fhat_i(v,k)|² dv.
At each original source mode and time, ∫_(v)^T ν k² exp(−νk²(t−v))dt≤1. Therefore (1) implies the fully shared bound
    Σ_i∫_a^T Q_i^s(t)dt ≤ C E(a)²/ν                     (2)
through all actual overlapping windows, all returns, even if the partition is countably infinite. This is the same ordinary energy, NOT a new reserve to add to earlier source bounds. Arbitrary refinements do not multiply its finite constant. For a finite binary partition, the heat-norm cross term has finite absolute time integral by Cauchy–Schwarz applied to (2); for countably many pair cross terms, do NOT infer absolute summability over i,j from an ℓ² bound. The common response is the exact sum, not a sum of independent squares.

## 3. Classical div–curl pays the actual FULL projected force in L¹, including pressure
The direct split cannot simply reuse (1): multiplying an H^(−3/2) distribution by an arbitrary marker is not a bounded operation. We use a different consequence of the same ordinary energy, not extra dissipation.

For the real Hardy space mathcal H¹(R³), the Coifman–Lions–Meyer–Semmes div–curl theorem for L² vector fields with div E=0 and curl B=0 gives ||E·B||_mathcalH¹≤C||E||₂||B||₂. It applies componentwise with E=u, B=∇u_l, from actual incompressibility and exact curl of a gradient. Thus
    ||u·∇u||_mathcalH¹ ≤ C||u||₂||∇u||₂.
The Leray projector is identity plus second Riesz transforms, classical Calderón–Zygmund operators bounded mathcal H¹→L¹. To see the required endpoint bound, an H¹ atom supported on a ball has L² norm ≤|B|^(−1/2), giving L¹ output on twice the ball by L² boundedness; outside, its zero mean and the smooth kernel derivative O(|x|^(−4)) give an integrable tail with uniform atom constant. Sum the atomic coefficients. Consequently the ACTUAL projected force, including its nonlocal pressure, satisfies
    ||F(v)||₁ ≤ C||u(v)||₂||∇u(v)||₂,
    ∫_a^T ||F(v)||₁² dv ≤ C E(a)²/ν.                  (3)
This is a full-field div–curl cancellation, not generic L¹ boundedness of Π (which is false). The direct source F_i^d=Π(χ_iF) need NOT be L¹; we use only the Fourier multiplier norm of Π≤1. No illicit application of Hardy cancellation to χ_i F itself.

Literature verified 31.12: the direct use of CLMS div–curl for the advective NS term is explicitly discussed in [Bradshaw–Grujić, *Blow-up scenarios...*, §2, p.3](https://arxiv.org/pdf/1303.0257#page=3); related classical Hardy/Riesz characterization in [Fefferman–Stein, *H^p spaces of several variables* (1972), original paper](https://scispace.com/pdf/h-p-spaces-of-several-variables-527lzoojy1.pdf). We use the classical result, not claim novelty or borrow a conditional regularity theorem as unconditional.

## 4. Direct full-force zones: logarithmic borderline bound with vanishing leading coefficient
At fixed source time v put w_i=χ_i(v)F(v)∈L¹. Then
    Σ_i ||w_i||₁ = ||F||₁,   Σ_i ||w_i||₁²≤||F||₁².
For R>0 define the actual Fourier tail
    G(R)=∫_a^T Σ_i sup_(|ξ|≥R) |what_i(v,ξ)|² dv.
By Riemann–Lebesgue for each integrable w_i, for each fixed source time the sup tends to zero as R→∞. The countable sum is dominated by C||F(v)||₁² (Fourier normalization constants included), from the last display. First dominated convergence over i, then over v using (3), proves
    G(R)→0,    0≤G(R)≤C E(a)²/ν.                     (4)
The rate can depend on the actual fixed partition and history; no uniform modulus over partitions fitted separately for every endpoint is asserted. G is well-defined by measurable frequency sup over a countable dense set. Also |Fhat_i^d|≤|what_i| by Π's Fourier norm, even though F_i^d may not be L¹.

On any admitted mode k, the actual band upper cap k≤C_data e^ρ gives
    1/(1+ρ) ≤ C_data/[1+log_+(k/k_ref)]
for a fixed dimensional reference k_ref>0. Up to any prefix endpoint t, all admitted k are ≤C_data e^ρ(t). Apply the same weighted heat Cauchy convolution as in §2 to Q_i^d, with the original ancestor indicators. Multiplying by the preceding record weight, integrating source and receiver time by Tonelli, using the unit heat kernel time integral, and integrating on spherical directions bounded by G(k), gives
    Σ_i∫_a^t Q_i^d(v)/(1+ρ(v)) dv
       ≤ C_data∫_(k_min)^(C_data e^ρ(t))
               G(k) / [k(1+log_+(k/k_ref))] dk.       (5)
This uses ALL physical times, not just first passage levels. No bound on time overlap or number of material resets was assumed; masks and ancestors can move as before. On a hypothetical unbounded record path ρ(t)→∞, (4) and weighted Cesàro give the sharper conclusion
    Σ_i∫_a^t Q_i^d(v)/(1+ρ(v)) dv = o(log(2+ρ(t))).  (6)
Proof: for any ε>0 pick fixed R with G(k)≤ε above R, split the integral at R; the bounded initial term divided by log(2+ρ)→0, and the rest has limsup ≤C ε. Likewise exponent 1+ε in place of weight exponent 1 gives a uniformly finite Σ∫Q_i^d/(1+ρ)^(1+ε). This is a genuine all-zone logarithmic amplitude price for the direct full-force response, without any bound on material boundary stretching. Do NOT infer unweighted finiteness of every direct-zone Q_i, or finiteness of all cross pairs in the target signed norm. We keep the original total Q finite as already proved; (6) controls spatially split direct amplitudes, not a new local energy supply.

## 5. Physical interface exchanges: exact signed ordinary energy ledger
For smooth material markers D_tχ_i=0 on the actual field, define E_i=∫χ_i |u|²/2 and D_i=ν∫χ_i |∇u|². The full local kinetic law gives exactly
    E_i′ = −D_i + J_i,
    J_i=∫p u·∇χ_i + ν∫(|u|²/2) Δχ_i.                (7)
Advective boundary motion cancels from the material derivative; pressure and viscous interface flux are signed, not negative individually. For any contiguous interval [b,t] with justified spatial integration by parts,
    ∫_b^t J_i = E_i(t)−E_i(b)+∫_b^t D_i.
Thus
    Σ_i |∫_b^t J_i| ≤ 2E(b),     Σ_i∫_b^t J_i=0.    (8)
Use E_i,D_i≥0, ΣE_i=E and ΣD_i=2νZ: E(t)+Σ∫D_i=E(b). This argument extends to countable partitions with each identity justified; it needs no uniform ∇χ bound. In particular weighting by w(t)=1/(1+ρ(t)), monotone nonincreasing, integrate the signed primitive by parts to yield
    Σ_i |∫_b^t w J_i| ≤ 2E(b)w(b).                  (9)
The bound holds for every single contiguous component of the existing active clock (and the full history). It does not bound Σ_i∫|J_i| through arbitrary returns, nor does it mean sums over an arbitrary set of disconnected active components are free. All component endpoints and exact common record bookkeeping must stay. Neither (8) nor (9) is a high-band pressure-work estimate. The two zones can repeatedly exchange energy; at ordinary kinetic level the signed integrated exchange is finite. Passing this fact to the actual high-frequency adjoint work is the missing leverage.

## 6. Exact target and honest remaining gap
MID-LEVERAGE proves the necessary signed divergence on a possible singular path:
    ∫_(J_R∩[a,t]) R_fresh/[μ(1+ρ)] ≥ (3/2)log(1+ρ(t))−C.
The direct-zone amplitude price on the SAME weight is o(log(2+ρ)) by (6). Hence a sufficient concrete missing lemma is
    R_fresh(t) ≤ C_data μ(t) Σ_i Q_i^d(t) + μ(t)(1+ρ(t)) L(t)
on J_R, with ∫_a^T L_+ finite, or the corresponding **signed integrated** inequality with bounded error. If established from the actual full-history pressure, deformation, commutator and complete negative D_0, it contradicts the required divergence. No proof of this lemma yet; no pointwise cancellation is assumed. The estimate (6) alone is an amplitude bound, not a sign-work bound; a coefficient depending on a large power of Z can still evade it. The direct member allocation is not invariant under re-routing interface stress; the complete signed R_fresh must remain invariant. Negative interface cross observed in the discrete replay is not a new reserve. 
DOKAZANO: (1)–(9) under stated standard smooth-prefix hypotheses, with exact finite or countable same-history partitions and full pressure, including the little-o limit for the fixed actual partition on a finite maximal interval. UVJETNO: the last signed leverage lemma would close this route. OPEN: that lemma / original shared logarithmic upper bound and global regularity. No new masks, no ¾D₃ expenditure, no numerical PASS.
