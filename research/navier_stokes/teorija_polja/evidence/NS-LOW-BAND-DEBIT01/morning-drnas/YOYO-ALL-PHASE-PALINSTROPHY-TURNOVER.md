# YOYO — all-phase cumulative palinstrophy turnover and repeated denominator relaxation

23 Dec 2026. Follow-up to coupled production–dissipation ratio and the short-time carrier lemma. This note distinguishes an exact cumulative same-flow weighted estimate, an exact finite-family periodic mechanism that rules out a stronger inference, and the remaining unweighted record-coercive obligation. No numerical claim and no global regularity claim. This is not a new dissipative credit in the existing B-stock ledger.

## 1. Uniform actual-D turnover on a single full-space flow

Use smooth unforced 3D Navier–Stokes on R³, ν>0, E=||u||₂²/2, Z=||ω||₂²/2, d=||∇ω||₂², D=νd, L=||Δω||₂². All estimates are on the smooth existence interval, by valid global integrations by parts; no regularity beyond that interval is assumed. The zero solution is trivial. E′=−2νZ and Z′=P−D.

From the already audited exact coupled equations,
D′=2ν(X+Y−I)−2ν²L,
where X=∫Σ_j ∂jω·S∂jω, Y=∫Σ_j ∂jω·(∂jS)ω, I=∫Σ_jk S_jk ∂jω·∂kω. Hölder, L³ Riesz bounds and GN yield
|X+Y−I| ≤ C ||ω||₃ ||∇ω||₃²
≤ C Z^(1/4) d^(3/4) L^(1/2).
All three signed terms are accounted for; no cancellation or pressure sign is assumed. Young gives
D′+ν² L ≤ C ν^(-3/2) Z^(1/2) D^(3/2).
The spectral Cauchy bound is 2Z L≥d², hence ν² L≥D²/(2Z). For D≥K ν^(-3)Z³ (take K≥16C²), the right-hand side of the Young estimate is ≤ν²L/2. For D<Kν^(-3) Z³, D^(1/6)≤K^(1/6)ν^(-1/2) Z^(1/2). Combining both sectors gives the global (all phases) estimate
**D′+(ν²/2)L ≤ C₁ν^(-2) Z D^(4/3)**.
The constant is universal apart from ν as indicated. No clipping in time or assumption on record number enters this estimate.

For fixed d₀>0 set V=(D+d₀)^(-1/3), and define A_T=C₁ν^(-2)∫₀ᵀ Z dt ≤ C₁ E₀/(2ν³). Then
(ν²/2) ∫₀ᵀ L/(D+d₀)^(4/3) dt ≤ A_T+3[V(T)−V(0)] ≤ A_T+3d₀^(-1/3).
Likewise ∫(D′)_+/(D+d₀)^(4/3) ≤ A_T. Since ∫D′/(D+d₀)^(4/3)=−3[V(T)−V(0)], we have
**∫₀ᵀ |D′|/(D+d₀)^(4/3) dt ≤ 2A_T+3d₀^(-1/3).**
Uniform in T, in the number of episodes, and in the maximum enstrophy reached before T. The corresponding negative-variation debit is at most A_T+3d₀^(-1/3). This uses the physical palinstrophy equation as an independent inequality, not an additional positive credit of previously allocated dissipation.

For arbitrary disjoint doubling intervals [a_i,b_i] with D(a_i)=D_i≥d₀, D(b_i)≥2D_i, the positive-variation integral on each is at least 3[(D_i+d₀)^(-1/3)−(2D_i+d₀)^(-1/3)]≥c D_i^(-1/3); therefore **Σ_i D_i^(-1/3)≤A_T/c**, with universal c>0. The same holds for down-crossing with the negative-variation budget. Nonmonotone interior motion is allowed. This prohibits arbitrarily many such full doublings at a fixed bounded positive palinstrophy level, but permits a summable inverse-cube-root cost along geometric growth. The weight 4/3 matches the energy-clock scaling: under u_λ=λu(λx,λ²t), Z_λ~λ, D_λ~λ³, L_λ~λ⁵; in the high-D regime the weighted integrals scale λ^-1 as ∫Zdt does. This is a scaling check, not a sharpness theorem.

## 2. Exact connection to the denominator contribution in R on advancing records

Let R=P/D, H=P-D. For nonzero data and advancing records (Z=M≥Z₀, H>0), D≥2νZ²/E₀ and D≤Cν^(-3)Z³ by Cauchy and the stretching GN bound P≤Cν^(-3/4)Z^(3/4)D^(3/4). Choose d₀≤2ν Z₀²/E₀. Thus unclipped D^-4/3≤2^(4/3)(D+d₀)^-4/3 on records. The positive denominator contribution to (log R)' is (−D′)_+/D, and the raw ratio derivative contribution is R(−D′)_+/D. Exactly,
R D^(1/3)=P D^(-2/3)≤Cν^(-3/4)Z^(3/4)D^(1/12)≤Cν^-1 Z.
Consequently
**∫_rec Z^-1 [R(−D′)_+/D] dt ≤ Cν^-1 ∫_rec (−D′)_+/D^(4/3) dt <∞**
uniformly, with the explicit earlier debit. The derivative of R/Z would have an additional exact nonpositive normalization on advancing records, but this alone does not control unweighted log M or J₊. Independently, R_+≤Cν^(-9/8) E₀^(3/8)D^(1/8): more precisely from d≥2Z²/E₀, R_+≤Cν^-1E₀^(3/8)d^(1/8)=Cν^(-9/8)E₀^(3/8)D^(1/8), hence ∫ on D≥d₀ of D^(-11/24)R_+(−D′)_+/D is finite. These are weighted contributions, not bounds on (R′)_+ itself; P′ remains signed and coupled.

## 3. Complementary exact periodic multiscale witness (NEMESIS)

The fact that individual fine-scale relaxations are rapid does not bound total positive variation of log R uniformly by just fixed energy, enstrophy, ν and elapsed time. This is a finite family of actual solutions, not a full-space or fixed-data global counterexample.

Use normalized periodic 2π cell, exact 2.5D u=(U(y,t),0,w(x,y,t)); U=A exp(−νk²t)cos ky and w_t+U w_x=νΔw. Full pressure is identically constant since nonlinear forcing is divergence free. Take base w(0)=B[cos(l₀x)+c sin(l₀x+ky)], c>0 and A,B chosen with base positive P*,D* (and P*>D* if desired). Choose k² distinct from [l₀²+c²(l₀²+k²)]/(1+c²). Add N carriers with distinct integers l_j=L₀ Q^(j−1)>l₀ and w_j(0)=a_j cos(l_jx), d_j=2^j D*, a_j²=2d_j/(νl_j⁴). Their energy and enstrophy increments are Σa_j²/4, Σa_j²l_j²/4. Solve the nonsingular two-by-two linear equations for A² and B² preserving exactly the original E*, Z*. For fixed N,Q, L₀→∞ makes increments arbitrarily small and amplitudes converge to original positive choices; P*,D* denote the original base quantities. Orthogonality in x frequency gives exact additive production and dissipation on the actual one forward solution for each N, because w equation is linear with the same U.

w_j=Re(a_j e^{il_j x−νl_j²t}g_j(y,t)), where g_t=νg_yy−il_j U g, g(0)=1. Skew imaginary multiplication and differentiated L² energy equations give ||g||₂≤1, ||g−1||₂≤C l_j t, ||g_y||₂≤C l_j t, ||g_yy||₂≤C(l_j t+l_j²t²). Constants uniform in A near original. Thus
D_j(t)=d_j e^(−2νl_j²t)||g_yy/l_j²−g||₂²,
with upper factor [1+C(t/l_j+t²)]² and lower factor [1−C l_jt−C(t/l_j+t²)]_+², and
|P_j(t)|≤||U_y||∞ ||w_j,x||₂||w_j,y||₂≤C a_j² l_j²t e^(−2νl_j²t)≤Cν^-1 a_j².
The bounds are exact inequalities from the actual scalar equation; high-carrier P remains small.

Fix η=.01, choose Q integer so e^(−2/Q)≥1−η and 2^(N+1)e^(−2Q)≤η. Put t_N=0, t_j=1/(ν l_j l_(j+1)) for j=N−1,...,1 and t₀=log(2^(N+1)/η)/(2ν L₀²). They satisfy t_N<t_(N−1)<...<t₀, and L₀ large makes t₀ smaller than any prescribed T; base P,D stay within relative η, carrier P sum <ηP*, and the above low-carrier error ≤η since l_i t_j≤1/(ν l_(j+1)) for i≤j. High carriers i>j have νl_i²t_j≥Q, hence total residual D_high≤~ηD*. At t₀ all carriers negligible. Accordingly
D(t_j)∈[(1−4η),(1+4η)]D*(2^(j+1)−1), P(t_j)∈[(1−2η),(1+2η)]P*, with endpoints included. It follows
R(t_(j−1))/R(t_j)≥[(1−2η)/(1+2η)][(1−4η)/(1+4η)](2^(j+1)−1)/(2^j−1)>1.5.
Therefore ∫₀^t₀ ((log R)′)_+ dt≥N log(1.5) on one actual smooth forward trajectory for each finite N, although elapsed time t₀ can be arbitrarily short, at exactly fixed initial E,Z,ν. In particular initial D grows ∼2^N and initial R becomes tiny. This establishes finite-family positive log-ratio variation, not raw R variation, not multiple R=1 advancing crossings, not R³ and not a fixed-initial-data infinite sequence. Most early phases may be H≤0. It is precisely a warning against treating a sum of short relaxation durations as a uniform cumulative record budget. Nonlinear restocking on a single flow is the missing mechanism, not the initial stock alone.

## 4. Decision and remaining obligation

Ruled out unweighted log-R variation controlled solely by initial E,Z,ν,T for general periodic fields. Established uniform all-phase weighted palinstrophy destruction and turnover, plus weighted log-ratio/raw ratio denominator debits on actual advancing records. The weights lose important high-record factors; neither these inequalities nor earlier short-carrier lemma bounds ∫F²dτ or ∫F dτ unweighted. No new credit assigned to the remaining actual B-stock heat, its record normalizer or any previous pressure/geometric reserve. The signed pure recent comparable HH vector forcing remains open and must be charged once. Do not equate this weighted result with regularity.

Independent analytic audit: both full-space all-phase estimate and weighted ratio connection were checked separately. Independent NEMESIS: exact periodic finite-carrier proof and weaker clipped M^-4 stock clock, which is not added as a second debit. No extra simulation needed for these identities.
