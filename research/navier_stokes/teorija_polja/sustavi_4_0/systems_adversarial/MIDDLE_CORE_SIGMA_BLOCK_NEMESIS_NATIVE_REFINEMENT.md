# DRNAS — NEMESIS za zajednički blok: σ-grupiranje, 20 rekorda i N320/half/N352
31.12.2026. **NUMERICAL_ONLY / REFINE_REQUIRED; GLOBAL REGULARITY — OPEN.** Companion to [signed sigma/pressure common block](MIDDLE_CORE_SIGMA_PHASE_PRESSURE_COMMON_BLOCK_GATE.md). Independent actual replay on already archived periodic fields; preserve all source SHA and failed gates. No pressure proxy, no global proof or new reserve. ¾D₃ untouched.

## 1. N32 equal-σ receiver/source audit, from actual t=0
Original actual periodic shear record_0 from the same N32 archived native SSPRK3 normal/half steps, ν=.004, two complete total enstrophy doublings. Source SHA and timing from [MID-HIGH-SELF-NEMESIS](MIDDLE_CORE_HIGH_SELF_NEMESIS_RECORD_REPLAY.md). No new input. Same frozen cutoff K_j=2^(2j/5) for its ENTIRE source history from original t=0 to t_(j+1), including j=1 past before t_1. Explicit fixed symmetric selected donor sets cap384 normal and half, cap768 normal, locked by max archived endpoint high gradient mode energies. Complete cycles only when all three wavevectors belong to the selected set; retain all ordered permutations, both conjugate signs. No local mode support assumption. Original strict continuum H² FAIL remains. Per-group complex energy/helicity cancellations reproduce ≤4.48e−19/1.31e−18 on full record samples; additional earlier source times included, errors in JSON.

At each actual native step sum completed groups' signed REAL work by equal σ. Compute actual J_self,J_mixed replacements from full projected high and mixed source (not just selected donors). For receiver time set D consisting of selected WHOLE sampled cells, evaluate W by exact backward exponential recursion:
    W_k = d_k (1−exp(−νσ h_k))/(νσ) + exp(−νσ h_k) W_(k+1), W_end=0.
For linearly interpolated true node source values in a cell, integrate W J analytically:
    J weighted exponential integral = b₀J_k+b₁(J_(k+1)−J_k),
    b₀=(1−e^(−νσh))/(νσ), b₁=1/(νσ)−(1−e^(−νσh))/[(νσ)²h].
Then ∫cell WJ = d_k h(J_k+J_(k+1))/(2νσ)+(W_(k+1)−d_k/(νσ))*weighted exponential integral. This is exact kernel and exact piecewise-linear-source quadrature, not a certificate of unknown between-node source behavior. Start at the original t=0 field, retain its W(a)T(a), integrate all source times even for j=1. Compare X_σ(D) to direct actual signed time trapezoid in each same σ. Initial old source tiny in this particular initial high cut (L¹ ~e−49), not a universal bound on its ratio.

### Whole record masks (not continuum Θ)
|run, cap, j|complete groups|σ levels|τ|λ_σ|ξ signed|selected signed/full P|‖X_Duhamel−X_direct‖₁|
|---|---:|---:|---:|---:|---:|---:|---:|
|normal,384,0|6926|58|.990130|.542650|.496605|.990348|4.50e−8|
|half,384,0|6926|58|.990135|.542673|.496629|.990351|1.19e−8|
|normal,384,1|6804|96|.938678|.295923|.255952|.867894|4.45e−7|
|half,384,1|6804|96|.938681|.295928|.255955|.867896|1.18e−7|
|normal,768,0|31218|109|.988418|.531307|.483600|.998793|4.51e−8|
|normal,768,1|27436|114|.920830|.267872|.236977|.951421|5.28e−7|

λ clearly improves τ; at cap768 (λ/τ)^4=.0834875 and .00716133, about 12× and 140× reduction of the **selected** fourth-power phase multiplier. ξ≤λ as required, so do not equate this with improvement over the known exact global signed factor. Signed coverage near one is NOT proof of absolute amplitude coverage. All quantities are finite selected periodic diagnostics, not a certified continuum phase upper.

Actual history source allocation for cap768 selected **signed X sum**, not squared amplitude:
|record|old W(a)T(a), signed|J_self source signed|J_mixed source signed|Duhamel sum|direct selected sum|full P integral|
|---|---:|---:|---:|---:|---:|---:|
|0|~2e−49|.00586266464|.00343510166|.00929776630|.00929779616|.00930903641|
|1|~1.7e−50|.08825635300|.02053919127|.10879554427|.10879536356|.11435041508|

The record1 cut explicitly used full 209 time steps from t=0, not just its 95 receiving steps; half used all 417 source steps for the same fixed mask. The source split above differs from the previously squared triad amplitude diagnostic, for which mixed sources dominated; both can be true because they measure different contractions. No double counting or interchange of signs. Full Q still negative both records. Full within-grid H² reconstruction max 3.0532e−15; exact archived source SHA in [sigma results](spatial_zone_replay/shear_sigma_groups_results.json).

### Receiver subsets and actual blocks
On sampled advancing record cells (running max endpoint increased), plus cheap-cell masks g≤M max(1,j) using actual Gram moments and the discrete π weight, compute τ, λ, X and a **selected-only diagnostic** F with full moments. This is not a bound for unselected cycles or the actual R³ Θ. In particular sampled front record1 had no cheap cells even at M=10^6 for cap384; taking D=∅ gives phase cost 0 but pressure complement deficit is not known. For J=1 (j=1 only), sampled-front D=all available advanced cells:
|run|μ_1|selected-only F proxy|d_1, B^p|actual S_1|w_1 S_1 (trap)|
|---|---:|---:|---|---:|---:|
|N32 normal, cap384|.03937461|1.1846758e7|NA|−.03860758|−.0158053 (rounded)|
|N32 half, cap384|.03937450|1.1847140e7|NA|−.03860609|−.0158047 (rounded)|
|N32 normal, cap768|.03937461|7.9541737e6|NA|−.03860758|−.0158053 (rounded)|
No claim of a numerical test of the actual Σd,ΣF joint condition. Pressure B^p requires the complete history of actual advective adjoint drift U(t,s)^*b_t; that has not been computed here. Do not replace it by instantaneous pressure work, pressure norm, or P_self. For actual N96 record1 weights w1=.40938389085, K₀=1/1.5/2/4 weighted S1 Simpson = −.01578998009, −.04371371463, −.03755351519, −.01049811199 (trapezoid −.01579025963, −.04371408423, −.03755398749, −.01049854193). Actual archives stop after first two records, so J=2,4,8 lack t4,t8,t16. N320 has only j=0. Neither block cost estimated from missing future data.

## 2. Preserve exact finite 20-doubling periodic adverse example
Independent rational [countertest20_blocks.py](donor_reuse/countertest20_blocks.py) verifies the full analytic counterexample already in pressure donor reuse §6.4 (periodic exact passive shear, constant pressure, ν=δ/m). Parameters m=256, δ=10^-14, T=4096, K₀=1. Half of initial energy in noninteracting low mode; active cut K_j stays <256 through j=19. Exact positive lower ratio Z(T/m)/Z(0) exceeds 4,186,550.49387>2^20, hence all 20 distinct first hits. Strictly decaying low noninteracting mode gives S_j=1+Δloss_low/R_j>1 on every completed record, with Σ|1−S_j|<1.907320e−20. All four requested dyadic blocks:
|J|Σ_{J≤j<2J} w_j|weighted S block|upper bound excess|all (1−S_j)_+|
|---:|---:|---|---:|---:|
|1|.40938389085|strictly greater|7.8083e−21|0|
|2|.51555870633|strictly greater|5.5402e−21|0|
|4|.59175257695|strictly greater|3.5044e−21|0|
|8|.63862494703|strictly greater|2.0199e−21|0|
This is exact finite analytic periodic counterexample, globally smooth by reduced equation, not R³ and not B^p joint lemma numerical test. No extrapolation to infinitely many records.

For corresponding legal finite R³ family (20) in pressure donor reuse, the high spatial scaling uses u_s(0)=s w_*(0,sx)+c_s b₀(x) with c_s→1 and fixed full kinetic energy. By Cauchy of cross gradient, Z_s(0)=s Z(w_*(0))+O(√s)+O(1). To attain larger finite N, unscaled w_* etc and required s depend on N/ε. The small error C_N(1+log s)/s is not uniform across N and Z₀, and Z_s grows unbounded as s grows. Thus no counterexample on one fixed initial field with infinitely many records established. It does reject a uniform finite-deficit rule with fixed E,ν,K₀ only. No deletion of full pressure.

## 3. Real added native states at K4 on N320, dt/2, N352
All three ORIGINAL accepted numerical first-record archives, ν=10^-8, half R=674.125032. Use pinned original `NEMESIS_first_doubling_refinement.py` SHA256 27f1b9a32225539659429a37ae0963d9b42676f153ef014526ff6dbc89bcb7ce. Decode archived full fields and exact original native dt, actual RK4 same discrete full rotation/Leray pressure operator. For each of 15 original saved fields replay following two actual original native steps, at late .06045 replay all remaining accepted steps, verify every added state against exact archived native history SHA. Also independently reproduce fractional late_actual from bracket_left, byte hash exact; keep terminal duplicates only once in quadrature. Expanded nodes are real verified numerical states, not interpolation; importantly they cluster after original anchors and at the final tail, not uniform dense time grid nor all native states. See full source, dt, archive SHA and reproducible additional indices/aggregate per-state manifest [results JSON](donor_reuse/n320_k4_native_refine_results.json).

|control|original nodes|unique actual nodes expanded|additional RK/fractional hash discrepancy|
|---|---:|---:|---:|
|N320 primary|15|51|0|
|N320 dt/2|15|61|0|
|N352 spatial|15|51|0|

Total **163** unique-per-control actual node rows. Original 1739/3478/1739 numerical steps; no new whole-run claim. Exact Grid native shapes and guards from pinned solver. For K=4 compute actual Q and its instantaneous derivative
    v=P_>4u, a=P_>4(u_t)=P_>4(F−νLu),
    Q′=〈La,F_v〉+〈Lv,Π(a×curl v+v×curl a)〉−2ν〈Lv,La〉.
These are full actual field calculations; no derivative fit from scalar history. Hermite quadrature uses endpoint derivatives h(Q₀+Q₁)/2+h²(Q₀′−Q₁′)/12, not an interval-certified derivative remainder. Pressures remain in actual F.

|control|K4/R trapezoid original|expanded trapezoid|expanded Simpson|expanded Hermite|
|---|---:|---:|---:|---:|
|N320|+5.96262277e−6|+6.55526768e−7|−.0001320519508|−.0001346257202|
|N320 half|+5.96262277e−6|+3.27829595e−6|−.0001320072285|−.0001346434970|
|N352|+5.96262277e−6|+6.55526768e−7|−.0001320519508|−.0001346257202|

Both fine spatial and temporal control confirm negative derivative-aware integration while trapezoid still positive. **REFINE_Q** remains; cannot promote a sign to accepted quadrature. The additional archived bracket/late node-only and expanded node sets test actual changes to the node set, but a full independent uniformly shifted dense grid/rigorous between-node bound has NOT been completed. No prior accepted gate repurposed for this new functional. N352 has 33 negative Q4 nodes of 51; no unsampled sign inference.

For K=2 evaluate (Y−Q2) directly rather than subtracting two large nearly equal works. With l=P_≤2u and v=u−l,
    Y−Q2 =〈Ll,F_full〉+〈Lv,l×curl l+l×curl v+v×curl l〉−ν||Ll||².
Leray can be omitted from this GLOBAL divergence-free test only; full actual F and pressure unchanged. Expanded normalized Simpson values:
|control|direct (Y−Q2)/R|mixed high|low output P|low viscosity|S_K2|
|---|---:|---:|---:|---:|---:|
|N320|1.3665771998575e−7|1.4140160799083e−7|−4.74388778561e−9|2.19467126e−16|1.00000297239|
|N320 half|1.3665771505592e−7|1.4140160594107e−7|−4.74389066568e−9|2.19467125e−16|1.00000304162|
|N352|1.3665771998576e−7|1.4140160799084e−7|−4.74388778561e−9|2.19467126e−16|1.00000297239|

Max direct-vs-subtraction pointwise absolute discrepancy ≤1.44e−11. This confirms finite K2 active but almost trivial cut; tiny low energy E_low(0)=8e−6, Z_low(0)=3.2e−5. Near-unit K2 not evidence of persistent high-only regeneration at all later record cutoffs; K4 removes meaningful lower modes and self integrated work near zero. Report Q2 and Y separately, not replace by actual high storage evolution.

Reproduction code [n320_k4_native_refine.py](donor_reuse/n320_k4_native_refine.py) uses original pinned solver and original local ZIPs (source SHA and archive SHA required); equivalent of independent NEMESIS run, syntax checked. It reconstructs the exact actual native added nodes and derivative-aware integration with mismatch preservation. Output row manifest hash based on sorted time, each index/field SHA pair validated against source history or fractional replay. No separate full rerun by root claimed. [Exact rational 20 block test](donor_reuse/countertest20_blocks.py) executed independently, and [N32 sigma history code](spatial_zone_replay/shear_sigma_groups.py) executed for all quoted controls.

## 4. Status
NEMESIS numerical controls complete to the extent actual data/admitted time allowed. No valid B_j^p receiver values computed (missing actual full adjoint drift). Actual J=2,4,8 blocks beyond available complete-record archives; exact 20 periodic adverse case instead kept. Strict continuum and new K4 quadrature failures retained. **OPEN:** actual same-history D_j with simultaneous average pressure deficit and phase cost O(J²), or the joint dual upper in analytic report. The finite positive/negative data do not establish either direction globally. ¾D₃ untouched.
