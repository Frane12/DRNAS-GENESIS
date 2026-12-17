# DRNAS YO-YO — disjoint first-record renewal and dissipation price 31
17 December 2026. Targeted continuation of CRITICAL-RECORD-CUTOFF30 (2bec8cd72dd12b368babb7a7ea0e5fcd3ef5fc2b), UV-RESERVE-CUTOFF29, DIRECT-RESTART18 and SIGNED-NEAR-REDUCTION17. Same actual trajectory, W, rho=1/16, alpha=2nu K², Q and prefix B* for the RAW08 criterion. One concrete target: force temporally disjoint renewal windows at successive records, and prove a paid minimum lifetime. No theorem admission or bibliographic novelty claim.

## 1. Exact signed renewal in disjoint record intervals, R3
Smooth real finite-energy unforced solenoidal NS on [0,T), finite T, nu>0, unitary Fourier and H^s smooth compact prefixes. Let M(t)=sup_{r>0} r F_r(t)/nu², F_r=||P_{>=r}u||²/2. Hypothesize unbounded M as in 30. Choose levels H_j=8^j H_base above initial M, first times T_j and maximizing radii 2K_j; K_j>=nu² H_j/(2E0)->infinity. On [0,T_j] M<=H_j. Freeze K=K_j. Write h=nu² H_j/K (energy), B*=sup_[0,T_j] F_(K/2)<=2h and F=F_W. At the endpoint f=F(T_j)>=h/2. By layer cake,
 F(t)=int_K^(2K) [2r/(3K²)] F_r(t) dr <= 2nu² M(t)/(3K).
In particular F(T_(j-1))<=h/12, and F<=2h/3 on the whole prefix.

Let Z=F-rho B(t). Z(T_j)>0 since F(T_j)>=B*/4. Let s_j be the largest of T_(j-1), T_j-tau (tau=1/(nu K²)), and the left endpoint of the positive connected excursion of Z containing T_j (possibly 0). Then [s_j,T_j] is eligible, of strictly positive length, and distinct such windows have disjoint interiors. The exact weighted total-source integral A_j B* (here A_j is this actual signed window value, not a supremum) equals F(T_j)-exp(-alpha(T_j-s_j))F(s_j). Three cases give:
 - if s_j is an excursion zero: >= f-rho B* >= 3B*/16;
 - if s_j=T_(j-1): >= h/2-h/12=5h/12 >=5B*/24;
 - if s_j=T_j-tau: >=h(1/2-(2/3)e^-2) >=B*(1/4-e^-2/3) >3B*/16.
Ties are harmless. This localizes 30's necessary renewal to the actual new record interval, instead of an arbitrary maximizer over the entire prefix that could occur before the previous record. By 17 the original far contribution divided by B* is uniformly o(1) on these short windows, since K_j->infinity and int Y<infty on this fixed path. By 29–30 choose L,R based on H_j, retain the unused high reserve if desired. Thus on the SAME disjoint windows,
 int_s^T exp(-alpha(T-v)) [J(c)-nu D_lo](v) dv >= (3/16-o(1)) B* >= (3/16-o(1)) nu² H_j/(2K_j).
This is a necessary signed work demand, not a physical energy loss or proof of its summability. No positive-part integrand, no monotonicity of B,F,Z.

## 2. A paid minimum lifetime in each disjoint record interval
Auxiliary split ONLY for a pointwise full J_W bound: a=P_{<K/2}u, b=P_{>=K/2}u; this does not change original Q or signed band test. By the commutator inequality in 17 with Q=K/2 (strict low support), |J_far|<=(16/3)L_a B, L_a=(2pi)^(-3/2)int r|ahat|. By the same dyadic shell proof as 30, on the prefix L_a<=C_a nu K² sqrt(H_j), C_a=sqrt(31/5)/(12pi) (sum squared shell radii K²/12). The complementary ramp gradient for b satisfies G<=C_G nu K² sqrt(H_j), C_G=(sqrt(3413/2835)+sqrt(31/5)/3)/pi, using 30's conservative full shell sum. Since <b,(b.grad)b>=0, |J_near|=|< (1-W)b,(b.grad)b>|<=2G B. Hence
 |J_W| <= C_J nu K² sqrt(H_j) B <= 2 C_J nu³ K H_j^(3/2)=Jcap,
 C_J=(16/3)C_a+2C_G=1.5791588144037674.
This is a full-flux magnitude cap, no signed smallness claimed. F'<=Jcap by the actual spectral energy balance and nu D_W>=0. Let a_j be the last time between T_(j-1) and T_j with F=f/2 (exists since F(T_(j-1))<=h/12<f/2). Then F>=f/2 throughout [a_j,T_j], and its length is >=f/(2Jcap). Define delta=f/(2Jcap). On the final delta interval F(v)>=f-Jcap(T_j-v), with F(T_j)=f. Since Y>=D_W>=2K² F, the original total energy dissipation pays
 T_j-a_j >= 1/(8 C_J nu K_j² sqrt(H_j)),
 E(a_j)-E(T_j)=nu int_(a_j)^T_j Y >= (3nu K² f²)/(4Jcap) >= 3nu² sqrt(H_j)/(32 C_J K_j).
The factor 3/4 follows from integrating the linear lower triangle over delta; no viscosity counted twice. Summing over disjoint record intervals yields
 sum_j sqrt(H_j)/K_j <= (32 C_J/(3nu²)) E0.
Units: H dimensionless, Jcap energy/time, duration time, nu²/K energy. Note the lifetime interval [a_j,T_j] and RAW08 signed-memory interval [s_j,T_j] need not coincide, but both lie inside the same disjoint record interval. No claim that all positive production is confined there.

## 3. Exact obstruction and next
The minimum cost alone does not contradict infinite records: K_j>=nu² H_j/(2E0) already allows (indeed ensures for geometric H_j) summability of the lower-floor series sqrt(H_j)/K_j. For example abstract H_j=16^j,K_j=256^j in fixed reference units, nu=1, obey the geometric growth requirement and yield summable record-energy floors ~16^(-j), duration floors ~(1/262144)^j, and cost floors ~64^(-j). This is only an accounting example for necessary inequalities, NOT a constructed NS trajectory or a sufficient dynamical condition. A new constraint relating frequencies of successive records to signed transfer or a stronger quantity is required. No equivalence to material pressure/B_hi. Bounded critical pool still not a general continuation theorem; all-scale sufficient criterion 18/29 remains unchanged. R3 OPEN.

## 4. Executed finite algebra and fresh operational evidence
Local Python check.py seed171231: 10000 proposed rational normalized (B*,f) pairs, 9601 retained with f<=B*. All three window lower bounds checked exactly using exp(-2)<3/16 for the full-window conservative case; zero failures. Evaluated C_a,C_G,C_J and 12 exact geometric floor samples. No DNS, evolved N/dt convergence, or numerical R3 interval certificate. Script SHA256 ad3a9378919b16ca1bdabbc04d77faf1f18ff6c818b928db2c09722acb5b16ca, JSON 220d3c73b966b4aed5519db042c3e65fe751bd9a3c721fcd3e7c754da18fea11 (local, not separately uploaded). Reproduce scalar check by drawing B*=randint(8,32)/16, f=randint(8,10)/16 in units h; retain f<=B*, check f-B*/16>=3B*/16, f-1/12>=3B*/16 and f-(3/16)(2/3)>=3B*/16.

Verified main 2bec8cd7. NEW Actions run50025092487 at SHA6dad261c: proof_chain job154208122593 success; autonomous_research job154209071118 success; orchestrate job154209071199 in_progress at last check. Both finished-job logs downloaded, all three new artifacts downloaded and local SHA256 matched actual upload log digests; ZIP CRC passed:
 - 17101287850, 93 entries, SHA256 70967db2e452aa6655947d6d682f61fa1bc3c876dd4c61e5177f6c0602a71474. summary: 8 scoped relations, 6 entailed, 1 refuted, 1 unknown; no registered NHC cert, general regularity UNKNOWN.
 - 17102208620, one entry, SHA256 ca96c95f0bb899d48ef6342426728da10016c3353943d0450955fe8afb86188e.
 - 17102722211, 1538 entries, SHA256 89bf8af5398302f2e03c975f326914daa19a2131600385c70065da569824aca6. Memory byte-identical to previous item; 1479 distinct task IDs, latest 48 from source6dad261c: 10 ADMITTED_CONDITIONAL / 38 UNKNOWN_CATALOG; summary new_admitted_cases=0, 6 material_events (scheduler metric, not physics), UNKNOWN. No independent certificate replay, no fresh DNS inferred.
No duplicate dispatch; native CORE targeted route/DNS NOT_RUN for this cycle. No complete clock archive inventory or new physical late-record data, no ledger/index/schedule changes. Next single target: derive a constraint on successive K_j relative to H_j from the actual signed band-transfer dynamics, or isolate why such a constraint cannot follow from energy alone. Do not spend another cycle on the same scalar summability obstruction. R3 OPEN.
