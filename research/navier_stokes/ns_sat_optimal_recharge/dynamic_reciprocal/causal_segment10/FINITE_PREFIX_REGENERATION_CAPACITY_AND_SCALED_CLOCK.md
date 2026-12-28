# Finite-prefix regeneration capacity: uniform sector counts, joint product/clock and actual frequency cost
28 Dec 2026. **PROVED finite-prefix estimates and conditional regeneration counts, NOT total universal count.** No assumption of singularity or infinite history anywhere in derivation. Same actual R³ NS velocity from arbitrary fixed smooth nonzero finite-energy datum, positive ν. Arbitrary smooth prefix [0,T], arbitrary finite number n of complete first-passage stages M_j=2^jZ₀. No new J_E/A, 3/4 D3 untouched.

## 1. Uniform original clocks on any finite collection of complete stages, no singularity hypothesis

U′=−2νZ gives E_total:=Σ_{j<n}E_j=∫₀^{τ_n}Z≤U₀/(2ν), E_j=∫_{I_j}Z. If n=0 nothing to count. Prior to a later nonzero record U,Z>0 (zero velocity cannot create energy in unforced NS). All complete stages lie in [0,τ_n] and end at exact Z(b)=2M, start Z(a)=M, with no monotonicity between.

Use the actual enstrophy inequality |<N,Lu>|≤C Z^(3/4) A^(3/4). Young gives Z′≤K_ν Z³ and
(1/Z)′ ≥ ν A/Z²−Cν^−3 Z.
On EACH complete stage integrate the reciprocal, keeping true endpoint:
ν D_j:=ν∫_{I_j} A/Z² ≤ −1/(2 M_j)+Cν^−3 E_j ≤Cν^−3 E_j.
Thus Σ D_j≤Cν^−4 E_total, data-only, no Z floor and no hypothetical singularity. Deep in-stage falls are included in the exact integration. On an arbitrary prefix *after* the last record one could instead use Z+Z₀ to avoid a small-denominator endpoint; that is unnecessary for the original complete-stage product.

The full rotational force norm obeys ||N||²≤C Z^(3/2)A^(1/2), so for A_clock,j=∫||N||²/Z²,
A_clock,j≤C√(E_j D_j)≤C(ν) E_j, and Σ A_clock,j≤C(u₀,ν). Also Σ∫||u_t||²/Z²≤2Σ A_clock,j+2ν²Σ D_j. These are simultaneous consequences of the same original energy and reciprocal identities, not separate allowances. H² record barrier A≤max(A₀,Cν^−4 M(t)³) on smooth prefixes as previously proved remains valid, hence on each stage actual receiving b_j^λ≤C(u₀,ν)M_j². No assumed future bound.

## 2. Uniform capacity of the already covered sectors and their exact complement

The actual causal e_j, Φ_j and q=Π_{u^⊥} Φ already yield I_j=||∇e_j||²/M_j≥κ², κ=√(3/2)−1>0, B_j=∫ Z²||q||²=I_j P_j/(2ν), P_j=M_j δ_j Θ_j, with 0<δ_j≤1, 0<Θ_j≤4 on a completed stage. By actual stage Cauchy I_j²≤A_clock,j B_j,
A_clock,j P_j≥2ν I_j≥2νκ².
Together with A_clock,j≤C√(D_j E_j),
Σ_{j<n}1/P_j ≤ C(u₀,ν),
Σ_{j<n}1/(E_j P_j²) ≤ C(u₀,ν).
These bounds are uniform in finite n and in maximum record, on every available smooth prefix. No singularity hypothesis.

In particular for positive fixed thresholds R_0 (units of P), R_1 (units P/√M), S>0 (units M E),
# {j<n:P_j≤R_0} ≤ C R_0,
# {j<n:P_j≤R_1√M_j AND M_j E_j≤S} ≤ C R_1² S.
Stronger general second count # {j:E_jP_j²≤Q}≤C Q. The uncovered complement of the two displayed original sectors is exactly
P_j>R_0 AND (P_j>R_1√M_j OR M_j E_j>S).
Do not claim these stages are paid by the fixed count. For adaptive positive thresholds r_j,s_j, the only immediate consequences are the corresponding weighted sums over selected stages (Σ1/r_j ≤C when P≤r_j, and Σ1/(s_j r_j²)≤C when M E≤s_j and P≤r_j√M). No uniform cardinality for unbounded thresholds follows without a new divergent lower bound over the full covered index set. For example, a uniform data-only bound P_j≤R(1+j) on ALL stages would force log(n+1)≤CR by the first inequality; that bound is not established.

## 3. Exact joint dynamic law of actual accumulated product and scaled energy clock

On a fixed completed stage use the actual terminal e, H_s=e^(−νL(b−s)), Φ=L H_s e/M, I=||∇e||²/M, h=<Φ,u>/U, q=Φ−hu, ρ=<Φ,u>/(||Φ||√U). All depend on actual history, terminal field is fixed while s varies. Introduce the *partial accumulation* of the existing product, not a new physical storage:
P(s)=(2ν/I)∫_a^s Z(t)²||q(t)||²dt, S(s)=M∫_a^s Z dt.
Endpoints P(b)=P_j, S(b)=M_j E_j. Equivalently δ(s)=(2ν/(M I))∫_a^s||L H_t e||²dt and Θ(s)=the weighted average of (Z/M)²(1−ρ²) in this integral, so P(s)=M δ(s)Θ(s), including the exact normalized weight changes. On positive heat integrals Θ′=(||L H_s e||²/∫_a^s||L H_t e||²)( (Z/M)²(1−ρ²)−Θ), and P′=Mδ′(Z/M)²(1−ρ²). This cumulative partial product is nondecreasing by construction; **no monotonicity of the actual physical Z, q, δΘ at changing terminal or force is presumed**.

Exact joint clock law, S′=M Z>0:
dP/dS=(2ν/(I M)) Z||q||².
The full actual dynamic response from 3e834f7 is
(||q||²)′=2ν||∇q||²+4νh<q,Lu−(Z/U)u>−2h<q,N>,
so P″=(2ν/I)[2ZZ′||q||²+2νZ²||∇q||²+4νhZ²<q,Lu−cu>−2hZ²<q,N>], S″=M Z′. Differentiating dP/dS with respect to s gives exactly (2ν/(I M))[Z′||q||²+Z(||q||²)′]. All pressure-bearing physical N, deformation, geometric response and falling enstrophy retained. None of these signed identities establishes a uniform future upper on P_j, S_j or their product.

## 4. Actual regenerated frequency and finite stage price

Let λ_e=||L e||²/||∇e||² (gradient-energy-weighted squared frequency of true regenerated e_j, λ_e≤b_j^λ). True heat gives ||Φ(s)||²≤||Le||²/M²=I λ_e/M. Thus
P′≤2ν λ_e Z²/M≤4ν λ_e Z, so
P_j≤4ν λ_e E_j, equivalently P_j≤4ν(λ_e/M_j) S_j.
Combining actual A_clock,j≤C(ν) E_j and A_clock,j P_j≥2νκ² gives
E_j ≥ c(ν)/√λ_e, λ_e E_j²≥c(ν)>0, and Σ_{j<n}1/√λ_e≤C(u₀,ν).
This is a genuine physical frequency/energy tradeoff for every complete stage, not assuming its duration or peak value. For example stages with λ_e≤L_* have count ≤C√L_*; their min duration is ≥c/(2M_j√λ_e) because Z≤2M. On a stage with λ_e≤C_* M_j/U_j (actual transition-scale regenerated gradient mean), E_j≥c√(U_j/M_j), while P_j≤C S_j/U_j. Conversely S_j≤S forces λ_e≥c M_j²/S². These constraints do not force the frequency mean to remain low or U_j bounded below. In general λ_e≤CM_j² only gives the geometric E_j≥c/M_j. The sum of these lower bounds converges as j grows.

Exact heat finite-duration bound is sharper than dropping its factor: from per-k Cauchy applied to actual e,
I_j≤(1/(2νM_j))∫_I∫_B (1−exp(−2νλΔ_j))|N_hat|²
≤ (2 M_j/ν)(1−exp(−2ν b_j^λ Δ_j))A_clock,j.
Thus A_clock,j≥νκ²/[2M_j(1−exp(−2ν b_j^λΔ_j))]; small duration costs more, but with b~M² and Δ~M^−2 the stage lower is still of order 1/M. It is not a divergent per-record pricing law. No uniform lower on  relative angular separation is inferred from this heat cost.

For actual filtered high velocity Y_f=∇H_sP_Bχ_f u, endpoint ||Y(b)−Y(a)||≥κ√M. Its derivative is the true unprojected heat nonlinear force plus mask migration. On a complete smooth stage,
||∇H_sP_Bχ_f N||/√M ≤√(b/M)||N|| ≤C(u₀,ν)M²
by A≤CM³ and Z≤2M. The migration term ||∇H_sP_Bχ_f′u||/√M≤Cν b/L_j≤C M². Hence the true normalized endpoint movement has maximal speed ≤C(u₀,ν) M_j² and minimal duration ≥κ/(C M_j²). This is a data-only coefficient but an actual record-dependent rate, not a uniform finite number of events.

## 5. Exact cumulative minimum time / remaining energy, no assumption of singularity

From Z′≤Kν Z³:
Δ_j≥3/(8Kν M_j²), E_j≥1/(2Kν M_j)
by integrating reciprocal squared and reciprocal respectively (all off-record excursions allowed). For n consecutive complete future stages from τ_j,
U_j−U_{j+n}≥(2ν/(Kν M_j))(1−2^−n),
τ_{j+n}−τ_j≥(1/(2Kν M_j²))(1−4^−n).
Therefore if Kν M_j U_j/(2ν)=R_E<1, n≤−log₂(1−R_E). If 2Kν M_j²(T−τ_j)=R_T<1, n≤−log₄(1−R_T). These are genuine remaining finite-prefix capacity theorems when either actual ratio is below one. Otherwise the geometric lower costs saturate finite values and cannot imply a uniform global count.

Finally the actual full positive-growth amplitude-weighted rotation lower ∫||P_n^⊥N_t||≥νM_j/(2√U_j) and exact high filtered endpoint lower remain true on any finite complete stage, not singular-only. Their unweighted critical prices are not yet uniformly bounded by the paid energy clocks. CORE's explicit admissible scalar/heat/Gram models are finite-prefix countermodels to inferring a total count from these clocks alone (NOT NS solutions); its real local scale countertests do not establish an arbitrarily long complete fixed-datum NS record history.

**Conclusion:** We have uniform finite capacity of explicit sectors and exact coupled rate/energy/frequency costs on arbitrary smooth prefixes. The complement remains open: one cannot yet exclude arbitrary numbers of stages with increasing P_j and regenerated spectral mean/clock, whose individually lower prices can be geometrically summable. Proving a data-dependent finite TOTAL count would bound Z on finite horizons and give the standard H¹ continuation; that is not proved here. GLOBAL REGULARITY — OPEN.
