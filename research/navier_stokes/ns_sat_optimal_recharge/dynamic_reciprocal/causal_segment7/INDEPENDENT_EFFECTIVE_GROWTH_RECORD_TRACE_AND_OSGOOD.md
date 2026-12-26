# Independent effective enstrophy growth exponent, record-only action, and exact reentry jumps

26 Dec 2026. **DOKAZANO** exact physical derivatives, record trace with all reentry jumps, weaker sufficient continuation criterion and selected source-only Osgood sector. **OPEN** full-history bound and remaining HHHH dynamics. No global regularity claim. This is spectral record route, not identification with original geometric R_rem. Preserve full J_E/A and ¾D3.

Use unforced incompressible NS on R³, ν>0. U=||u||²=2E, Z=||ω||²=||∇u||² (raw, NOT half), A=||−Δu||², B=||∇Δu||², P=<N,−Δu>=∫ω·Sω, Y=P−νA=Z′/2, energy U′=−2νZ. G=∇u,S=sym G,Ω=skew G, K=∇²p, pressure Poisson −Δp=tr G²=|S|²−|ω|²/2. All identities on nonzero smooth prefixes, zero solution separate; compact positive-time intervals justify integrations. No uniform high-norm assumption.

## 1. Actual nonlinear material derivative

Material D_t=∂t+u·∇. Exact
```
D_t ω=Sω+νΔω,
D_t S=−S²−Ω²−K+νΔS,
Ωω=0.
```
Use divergence to differentiate spatial integral by material derivative. Then
```
P′=∫[|Sω|²−ω·Kω+ν(2Δω·Sω+ω·ΔSω)].
```
Pressure split K=K^0+(Δp/3)I produces
−ω·Kω=−ω·K^0ω+(|S|²|ω|²)/3−|ω|⁴/6.
The integrated ν group by parts equals
−2νΣ_a∫∂_aω·S∂_aω−4νΣ_a∫∂_aω·(∂_a S)ω.
Neither term has universal sign. Do not separately absolute-value before actual signed Y′=P′−νA′, A′=2GA−2νB, GA=<N,L_op²u>, L_op=−Δ.

For completeness exact P″ can be differentiated without new constitutive assumption: write W=D_tω, T=D_tS, Kdot=D_tK, C_Δ(f)=D_t(Δf)=Δ D_t f−(Δu·∇)f−2Σ_a(∂_a u·∇)∂_a f. Then
```
P″=∫ {2(Sω)·(Tω+SW) −2W·Kω−ω·Kdotω
 +ν[2 C_Δ(ω)·Sω+2Δω·Tω+2Δω·SW
     +2W·ΔS ω+ω·C_Δ(S)ω]}.
```
Material pressure Hessian:
(D_t K)_ij=∂ij(D_t p)−(∂i u·∇)∂j p−(∂j u·∇)∂i p−(∂ij u·∇)p,
−Δ D_t p = 2tr(G D_t G)−(Δu·∇)p−2Σ_a(∂_a u·∇)∂_a p,
D_t G=−G²−K+νΔG.
This retains transport commutators and full nonlocal pressure. It is an exact smooth-prefix derivative, not boundedness at a possible singular terminal time.

In prior full signed Fourier triad notation C_kpq, Q_kpq and σ=λ_k+λ_p+λ_q (q here wavevector), P=c_F Re∫λ_k C. Then Y′=c_F Re∫λ_k Q−ν c_F Re∫λ_k(σ+2λ_k)C+2ν²B. The positive high-gradient square in this TIME DERIVATIVE of Y cannot be dropped as negative dissipation. Earlier disjoint HHHH-sector removals concern receiving heat-window kernel, not this raw instantaneous λ-weight; their estimates do not transfer automatically. Preserve full pressure and actual signs.

## 2. Effective exponent and all zero events

On Y>0 define α=Z Y′/(2Y²)=d logY/d logZ along actual increasing smooth trajectory. q=Y_+/Z^(3/2), Jrate=q², H=Y_+/(2Z²) (H_norm, half raw h=Y_+/Z²). All AC on compact smooth prefix. No α defined at Y≤0 or divide by Y. By positive-part AC chain rule:
```
q′ =1_{Y>0}[Y′/Z^(3/2)−3Y²/Z^(5/2)] = (2α−3)√Z q² on Y>0,
(Jrate)′=2q q′=2(2α−3)√Z q³ there,
H′=(α−2)q² there.
```
q′,H′ zero a.e. on Y≤0. At an isolated activation/deactivation derivative may kink; formulas hold a.e., no dropped episode. At Y=0 never infer singular α sign. On each positive episode define finite clock τ=∫√Z dt; q_τ=(2α−3)q², and d(1/q)/dτ=3−2α away from zeros; cannot telescope reciprocal through q=0. Critical thresholds: α=3/2 for q growth, α=2 for H growth. Neither asserted universally.

The usual sufficient criterion finite J=∫q² follows
(logZ)′_+=2q√Z, ∫(logZ)′_+≤2√(J∫Z), with ∫Z≤U0/(2ν). Actual H¹ continuation then standard. But finite J is not necessary for providing an estimate before the continuation step; next criterion uses weaker record-only quantity.

## 3. Record-only energy/action relation and genuinely weaker sufficient criterion

M(t)=max_{s≤t}Z(s), L=log(M/Z₀), ℛ={M′>0} a.e. (on these times Z=M,Y>0), J_ℛ(t)=∫₀ᵗ1_ℛ q² ds. M,L locally AC; off growing records L′=0.
```
L′=2 1_ℛ q√Z=4 1_ℛ ZH.
```
For any a<t:
```
(L(t)−L(a))² ≤4[J_ℛ(t)−J_ℛ(a)] ∫_a^t 1_ℛ Z ds
               ≤4[J_ℛ(t)−J_ℛ(a)] ∫_a^t Z ds.
```
If hypothetical finite T* with unbounded M, L→∞ and energy tail ∫_a^T* Z→0 as a↑T*. Divide by L(t)² and take liminf, then a↑T*:
```
liminf_{t↑T*} J_ℛ(t)/(1+L(t))² = +∞.
```
Therefore the strictly weaker algebraic upper criterion J_ℛ(t)≤C(1+L(t))² uniformly is sufficient for bounded M and H¹ continuation. No need initial proof that ∫q² is finite. No claim any actual field separates these logical conditions; it is a weaker estimate target. Same energy argument for arbitrary positive Osgood ψ(L) with ∫₀∞ dℓ/ψ(ℓ)=∞: finite ∫_ℛ q²/ψ(L)² suffices via ∫ L′/ψ=2∫_ℛ q√Z/ψ. All thresholds on actual record times, not arbitrary sampling, all off-record excursions allowed.

### Exact parameter change, full/partial record layers

Let t(ℓ) be first upcrossing of L=ℓ, 0<ℓ<L(T), generalized inverse of nondecreasing AC L. Except null set of level values (including nontrivial plateaus), t(ℓ) lands at active growing-record time in the change-of-variable sense. Formula ∫f(t)L′(t)dt=∫f(t(ℓ))dℓ follows monotone AC area substitution; quantities evaluated on L′>0. Define H_rec(ℓ)=H(t(ℓ))>0 a.e. Then
```
J_ℛ(t)=∫₀^{L(t)} H_rec(ℓ)dℓ,
∫₀ᵗ1_ℛ Z ds =¼∫₀^{L(t)} dℓ/H_rec(ℓ).
```
Exact because q²/L′=Y/(2Z²)=H where L′>0. No forced completion of final layer. For each full unit log-record layer k:
```
(∫_k^{k+1} H_rec)(∫_k^{k+1}1/H_rec)≥1,
ΔJ_ℛ,k · ΔEclock_ℛ,k≥1/4.
```
If L unbounded in finite physical time, each late layer energy cost tends zero, so its record J action tends infinity. Moreover mean H_rec up to L grows faster than L because J_ℛ/L²→∞. This is necessary actual cumulative normalized growth, not a proof of impossible it.

## 4. Exact threshold regeneration between record episodes: measure law

On each uninterrupted increasing record interval H′/L′=(α−2)H. But record-coordinate trace jumps upon reentry after below-record excursion; cannot propagate this ODE through plateaus by dropping jumps. On each compact smooth prefix H AC/BV. For test φ compact supported inside (0,L(T)):
```
−∫ H_rec(ℓ) φ′(ℓ)dℓ = −∫ H(t)φ′(L(t))L′(t)dt
                       = ∫ φ(L(t)) H′(t)dt.
```
Thus derivative of trace is pushforward of H′dt. On contact {Z=M} with L′=0, Z′=0,H=0, H′=0 a.e. On growing records ac density (α−2)H_rec follows above. Off-contact open set {Z<M} is disjoint union of excursions (a_i,b_i) where L constant. For each interior completed excursion, H(a_i)=0 (departure tangent from running max), H(b_i)≥0 (actual reentry slope). Therefore
```
dH_rec(ℓ)=(α(t(ℓ))−2) H_rec(ℓ)dℓ
          + Σ_{completed interior excursions} H(b_i) δ_{L(a_i)}.
```
Product (α−2)H_rec integrable on compact level range by H′dt even if α individually singular near zero. Positive jump sum ≤TV(H) on compact and well-defined for countably infinite excursions. Any initial plateau at L=0 encoded in H_rec(0+) (not fake reset); last incomplete excursion has no interior jump and is not forced to close at endpoint. If several excursions share level, only final one with positive reentry derivative produces nonzero jump, because positive derivative immediately raises L. Change representative at jump values irrelevant for ac integrals.

For fixed threshold H0>0, BV chain rule gives exact clipped log derivative:
```
d log_+(H_rec/H0)=1_{H_rec>H0}(α−2)dℓ
                  +Σ log_+(H(b_i)/H0) δ_{L(a_i)}.
```
At nontrivial jumps left trace zero; threshold avoids divide by vanishing H. Equivalently log(ε+H_rec) continuous derivative uses (α−2)H_rec/(ε+H_rec) and jump log(1+H(b_i)/ε). These are exact signed regeneration and damping with all reactivation events. No global BV bound at possible T*, no requirement that sums finite uniformly. For illustration conditional α≤2 on records where H>H0 plus uniform reentry amplitude bound would bound H, even arbitrarily many episodes; α≤2 alone does not. Actual high H could be recreated off-record.

## 5. Genuine new selected source-only Osgood record sector

Use actual spectral p=P/Z, m=A/Z,c=Z/U,γ=c/m,δ=1−γ,j=J_E/A=V+Δ²/m≥mδ²≥0. Established Bessel/nonlinearity estimate from full NS:
|p|≤K6 √Z m^(3/4)√δ, by <N,u>=0 and Cauchy with ||(L_op−c)u||²=A−cZ. Then on actual growing record m/Z=K_rec/U (K_rec=UA/M²), raw h=2H=Y/Z²≤|p|/Z and
```
h ≤ K6 √(K_rec/U) j^(1/4).
```
No assumption K_rec bounded, U lower floor, fixed sign of GA or α. Select any actual fresh measurable record sector where
```
j K_rec² /U² ≤ C ψ(L)^4
```
with positive Osgood ψ as above. Then h≤K6 C^(1/4)ψ(L), so its entire contribution to transformed record growth is finite:
```
∫_sector L′/ψ(L)dt ≤ 2K6 C^(1/4)∫_sector Zdt ≤2K6 C^(1/4) E0/ν.
```
This is a genuine proved source-only selected sector. It uses j as an observable in a pointwise inequality, not any second subtraction of full J_E/A. Assign disjoint ownership with earlier record source sectors; never add same record growth twice. On remaining true growing records where the displayed actual condition fails, no matching estimate established; off-record L′=0 by definition. If combined remaining transformed-record contribution were finite, Osgood divergence yields bounded M, then standard H¹ continuation. No assertion all configurations enter the selected sector or cross α threshold. No new assumption promoted to proof, no double spending of j or ¾D3.

**Status:** exact physical α dynamics, all record jumps, sharp weaker J_R target and genuine selected source sector proved. Uniform O(L²) record J bound / full remaining Osgood growth is not established by these identities. The actual late all-high nonlinear history obstruction from prior analysis is not closed. No general regularity claim.
