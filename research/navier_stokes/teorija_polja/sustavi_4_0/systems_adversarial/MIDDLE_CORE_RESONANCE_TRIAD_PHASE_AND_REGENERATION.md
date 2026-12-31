# DRNAS — unutarnja rezonancija? Fazna postojanost, potpuni ciklusi i stvarni rad
31.12.2026. **GLOBAL REGULARITY — OPEN; NUMERICAL_ONLY / REFINE_REQUIRED.** Frane proposed internal resonance as a possible mechanism restoring a favorable geometry of vortical zones. We test a precise alternative: nonlinear phase persistence of the SAME high-frequency complete triad cycles and their actual signed collective work. Phase persistence is not by itself periodic resonance or sufficient net growth. Connect to [MID-HIGH-SELF](MIDDLE_CORE_HIGH_SELF_RECORD_HELICAL_GRAM_GATE.md) and [local Gram gate](MIDDLE_CORE_FRONT_LOCAL_HELICAL_GRAM_AND_RELATIVE_ZONE_AUDIT.md). No new reserve, ¾D₃ untouched.

## 1. Exact phase description of the whole all-high term
Use v=P_{>K_j}u on fixed record I_j of the actual full R³ evolution. For p+q+r=0, real v admits the complex ordered rotational contraction
    z(p,q,r;t)=(2π)^(-3/2) (L vhat(r))·[vhat(p)×ωhat(q)].
Here Lvhat(r)=|r|²vhat(r), and ωhat(q)=i q×vhat(q). The bilinear Fourier pairing uses r=−(p+q), equivalent to conjugate test at the actual output k=p+q. All three wavevectors belong to the high field; outside support set z=0. On smooth finite prefixes:
    P(v)=Re∫∫ z(p,q,−p−q) dp dq.
Define a complete cycle T(p,q,r)=(1/6)Σ_permutations z. Permutations preserve the full integration measure, hence P=Re∫∫T. The factor 1/6 avoids counting the same permutations extra in the continuous double integral. In a discrete lattice one can equivalently group the actual ordered contributions by unordered signed triple and sum them (including conjugate groups). A spatial translation of the whole v multiplies the three Fourier factors by phases whose sum is zero, so this test does not confuse global rigid translation with triad phase.

Energy and helicity neutrality hold **inside each complete cycle**, even as complex algebra:
- replacing Lvhat(r) with vhat(r), swap p↔r for fixed q and the scalar triple product cancels.
- replacing Lvhat(r) with ωhat(r), swap q↔r for fixed p and it cancels.
- replacing ωhat(q) with c vhat(q) for fixed r, swap p↔q and it cancels.
So BOTH exact global neutralities can be imposed on every complete group before taking its absolute value. A single M-M→H input does not have these cancellations.

Let R_H=Lv−a v−bω be the actual two-invariant orthogonal residual of MID-HIGH-SELF, ||R_H||₂=β√A, with G=||∇v||², A=||Lv||². Let B=ω−c v with c the actual global Beltrami minimizing coefficient, ||B||₂=a₀√G. The same complete T can be computed with R_Hhat(r), vhat(p), Bhat(q). Hence its total instantaneous absolute amplitude
    ℳ(t)=∫∫ |T(p,q,−p−q;t)| dp dq
obeys by symmetrization, Fourier Young convolution and Cauchy
    ℳ(t)≤(2π)^(-3/2)||vhat||₁ ||R_H||₂ ||B||₂
         ≤ C_A βa₀ G^(3/4) A^(3/4).                (1)
The second step is the same Fourier Agmon split as before (Fourier L¹, not a local lattice constant). This bound charges the complete cycles, not sum of individual unbalanced positive receipts. It holds on every smooth finite R³ prefix, not a claim about a numerical torus constant.

## 2. Two distinct phase factors, and a necessary cumulative price
On a complete record write
    ℳ_j=∫_(I_j)ℳ(t)dt,
    P_j=∫_(I_j)P(v_j)dt,
    A_j^time=∫∫|∫_(I_j)T dt| dp dq,
    τ_j=A_j^time/ℳ_j,              0≤τ_j≤1,
    η_j=Re∫∫∫_(I_j)T / A_j^time,  −1≤η_j≤1.
When a denominator vanishes set the zero-work ratio to zero. Then exactly
    P_j=η_j τ_j ℳ_j.                               (2)
τ is temporal phase persistence of each completed cycle, η is the **collective signed constructivity among those cycles**. Large τ does not force η>0 or near one. Conjugate phases and opposite production signs can cancel even if each individual cycle has a very stable phase.

Put ξ_j=(η_j τ_j)_+. Retain the SAME full viscosity in original S_j and use (1)–(2):
    S_j≤R_j^(-1)∫[C_A ξ_j βa₀ G^(3/4)A^(3/4)−νA]dt
        ≤ C_* ν^(-3) ξ_j⁴/R_j ∫(βa₀)⁴G³ dt,       (3)
where C_*=27 C_A⁴/256 from the single scalar optimization over A≥0. If P_j≤0 the first bound with ξ=0 also holds. This is the actual full Q integral, not separate positive parts within each cycle. No double-counting of negative viscosity and no replacement of the earlier κ/local Gram gate; this is another valid upper for the same work.

Let m_j=∫I_j Z, finite total, and define the energy-weighted spectral factor
    b_j⁴ = [∫_(I_j)(βa₀)⁴ G³]/[R_j² m_j]   (zero if m_j=0).
Because G≤4R_j and G≤2Z, b_j⁴≤32. Then (3) gives
    S_j≤C_*ν^(-3) R_j m_j (ξ_j b_j)⁴.
Since hypothetical singular histories need S_j→1, they require eventually
    ξ_j b_j ≥ c ν^(3/4)(R_j m_j)^(-1/4),
    Σ_(j sufficiently late) 1/[R_j(ξ_j b_j)⁴] ≤ Cν^(-3) Σ m_j <∞.  (4)
This is a new necessary phase-geometry-time budget using one ordinary energy. In particular every sufficiently late record must escape ξ_j b_j≤Λ R_j^(-1/4) for any fixed Λ; and indices where R_j(ξ_j b_j)⁴≤C(1+j) have finite harmonic measure. A uniform such upper on any subset with divergent ∑1/j is a sufficient contradiction. Neither τ≈1 alone nor small but fixed positive η settles (4). No actual universal bound on ξ_j b_j has been proved.

## 3. What dynamically regenerates the phase?
At frozen K_j the actual high equation is v_t=-νLv+P_>(F_v+F_m), with full pressure and actual mixed source. Differentiate all three factors of z (and then take the same complete permutation sum). Since every position has the same σ=|p|²+|q|²+|r|²,
    T′=−νσ T+J_self+J_mixed.                      (5)
J_self is the sum of three source replacements by P_>F_v, and J_mixed by P_>F_m, not arbitrary forcing. Differentiation of ω is curl of the corresponding replacement. The mixed source includes all actual lower interactions; its paid *scalar high work* does not imply its replacements in (5) vanish.

Undivided exact real and angular laws:
    (|T|²/2)′=−νσ|T|²+Re[conj(T)(J_self+J_mixed)],
    Im[conj(T)T′]=Im[conj(T)(J_self+J_mixed)].       (6)
For T≠0 the second divided by |T|² is the phase derivative; no use of that division at a zero. Viscosity damps the triad amplitude without directly rotating its phase. Genuine rephasing or amplitude regeneration must arise from the actual nonlinear source replacements. In particular,
    T(t)=e^(−νσ(t−s))T(s)+∫_s^t e^(−νσ(t−r))(J_self+J_mixed)(r)dr.
Since σ≥3K_j² on admitted triples, old amplitude is damped at that rate, but short record durations may evade strong total damping. No assumption of external periodic forcing or dispersive waves in unforced NS. This is the precise test for the proposed internal resonance: coherent phase alone is not a new supply; sustained positive amplitude needs actual real source work. Pressure, both self and mixed, remains in (5). The original signed self Q, not the squared triad amplitude diagnostic, remains the proof target.

## 4. NEMESIS: actual complex triad phases on archived full shear record histories
Use original full t=0 archived N32 shear CFL/divisor2 and divisor4, same two genuine doublings with ν=.004, exact original steps and archived source hashes as in MID-HIGH-SELF-NEMESIS. Same real full projected velocity (periodic T³ mean convention), K₀=1, K₁=1.31950791. Independent SSPRK3 replays, relative H² checkpoint ≤3.0532e−15; original strict spatial H² FAIL remains. No R³ constants applied to torus.

For each record select a FIXED symmetric donor set (top spectral-gradient modes by max over the two actual archived endpoints, hence post-hoc measurement, not forecast). Enumerate all ordered pairs p,q in this set with high admitted output p+q in native Galerkin cube. Compute actual complex z at every time step; open selected pairs do NOT necessarily contain the whole triad cycle. Separately retain triplets whose THREE wavevectors are in the selected symmetric set, group all six permutations (or natural repeated-wavevector multiplicity) and both conjugate signs. This second selection preserves complete energy and helicity cancellations. It is not complete across all modes, so signed coverage vs full contraction is reported; absolute coverage is not certified by signed coverage.

|N32 control / record|selected donor cap|closed groups|phase persistence τ (closed)|signed ξ=ητ (closed)|signed coverage of full P|
|---|---:|---:|---:|---:|---:|
|normal/0|192|1542|.990541|.501616|.969479|
|half/0|192|1542|.990545|.501640|.969487|
|normal/1|192|1520|.980708|.291214|.664562|
|half/1|192|1520|.980712|.291217|.664565|
|normal/0|384|6926|.990130|.496605|.990348|
|normal/1|384|6804|.938678|.255952|.867894|
|normal/0|768|31218|.988418|.483600|.998793|
|normal/1|768|27436|.920830|.236977|.951421|

Complete group complex kinetic cancellation error ≤4.48e−19; helicity ≤1.31e−18 across these samples (physical handedness flips signed helicity but not cancellation). At 768, temporal phase persistence remains large but collective signed efficiency ξ falls to about 48% on first record and 24% on second, while full Q is negative both records and at **every** replay sample for K₀=1. Open donor-pair phases have selected τ=.9795/.9325 and signed coherence only .0802/.0319: this open-position metric is NOT the whole cycle and cannot be promoted. The closed cycle calculation is the appropriate comparison; increasing selected cap reduces the missing signed coverage markedly. The group amplitude includes complex imaginary terms with conjugate cancellations, not physical kinetic fractions.

Full integrated P(v)=.00930904 and .11435042 on normal record0/1; full high viscosity .01634612 and .15379192; full Q=−.00703709,−.03944151. Similar half-step. Thus persistent phases are demonstrably insufficient to generate the required **net** self work in these real histories. No universal decay of τ or ξ inferred.

The full (not selected) old self source thermal-overlap test uses current Lv(t) paired with e^(−ν(t−s)L)P_>F_v(s). Normalized mean cosine on actual sampled pairs at lag≈1 is .0904/.0884 in records 0/1, versus simultaneous .0424/.0934; half control .0921/.0880, .0417/.0934. The retained complete cycle coherence at lag≈1 for 192 is around .97, but the actual force-to-current-receiver cosine is small. This is direct evidence separating phase persistence of interactions from effective constructive force response. Actual lags recorded in JSON, not assumed uniform dt; no resolved periodic spectral peak or repeated re-lock time claimed.

## 5. NEMESIS: actual source of amplitude regeneration and angular cancellation
Most relevant to Frane's physical question: using the same fixed 384 donor selection and complete groups, evaluate J_self,J_mixed of (5) at EVERY actual archived replay step. Each of three replacements uses the FULL instantaneous projected source (not just selected donors), including both mixed and high self. This is not a finite difference of phase or an autonomous source-removal simulation. Let A_T=Σ_groups |T|²/2; exact (6) gives A_T′=C_self+C_mixed+C_heat. All numbers below are signed trapezoid integrals of that diagnostic, NOT the enstrophy or kinetic budget.

|run, record|C_self integrated|C_mixed integrated|C_heat integrated|actual ΔA_T|Δ minus integral|
|---|---:|---:|---:|---:|---:|
|N32 normal,0|+2.7974621e−6|+3.5418645e−6|−1.8132846e−7|+6.1566630e−6|−1.3352e−9|
|N32 half,0|+2.7970368e−6|+3.5412378e−6|−1.8127353e−7|+6.1566632e−6|−3.3793e−10|
|N32 normal,1|+.00011182480|+.00020598558|−.00002895194|+.00028883683|−2.1615e−8|
|N32 half,1|+.00011181918|+.00020597121|−.00002894911|+.00028883589|−5.3906e−9|

The mixed source accounts for 55.87% and 64.81% of the two combined positive signed amplitude source integrals, reproducible under dt/2. High self also contributes positive amplitude regeneration of selected cycle terms; **yet its full signed net enstrophy Q remains negative throughout**. The mixed source is a frequency interaction, not necessarily a third spatial material zone. This audit cannot assign causal roles to a removed source.

An even more direct phase-persistence test from (6): for each group calculate Im(conj(T) J_self) and Im(conj(T) J_mixed). Sum their absolute values over groups and integrate; then compare the absolute value AFTER summing the two source contributions inside each group/time. These are angular diagnostics weighted by |T|², not signed physical energy, and no division near zero.

|N32 normal/record|separate self angular activity|separate mixed angular activity|actual combined angular activity|combined / separate sum|
|---|---:|---:|---:|---:|
|0|1.9577751e−6|2.3462148e−6|7.2206833e−7|.167767|
|1|9.7833794e−5|9.9052148e−5|4.8906652e−5|.248401|

Half-step ratios .167766 and .248392. Thus roughly 83.2% and 75.2% of these separate weighted angular actions cancel **within the same actual cycles and times**. This is a specific observed mechanism for phase persistence: large opposite angular responses can keep the phase stable while both parts help regenerate triad amplitudes. It is not a universal sign theorem, not proof of an oscillatory periodic resonance, and not a new brake/reserve. This quantitative test supports investigating the user's hypothesis as a coupled nonlinear phase-balancing mechanism, rather than assuming an external frequency or asserting the high field is autonomous. The source selection remains finite (signed P coverage .99/.868 at cap384); no continuum PASS.

## 6. NEMESIS: actual late TG material channels and no stable common lag
From the existing native late TG A/B high-channel samples t=35.0954→38.9354, test trend and lag of exact signed C_(B←A), C_(A←B). Both positive on all 324 nodes; A→B rises monotonically on all four sampled runs, B→A has one or two sampled extrema only. No repeated cyclic sign exchange in this window. Raw correlations of levels .79–.98 reflect a shared rising trend and should not be called phase locking. Correlate FIRST differences instead, scanning signed lag ±.6 in actual sample units (positive lag means AB earlier than BA):
|run|lag zero r|largest |r| scanned / lag|
|---|---:|---:|
|N96|−.8357|−.8357 / 0|
|N128 minmod|−.4099|−.8495 / +.54|
|N128 upwind|−.4066|−.8238 / +.57|
|N160|+.7494|+.7494 / 0|
Even the derivative correlation sign fails to persist under spatial refinement. Lag correlations are descriptive, not causal inference or actual complex wave phase. This rejects a universal fixed-delay oscillation claim from these data, not all forms of nonlinear resonance. No new TG continuum PASS.

## 7. Reproduction and status
Source exact [shear replay provenance](MIDDLE_CORE_HIGH_SELF_NEMESIS_RECORD_REPLAY.md). [Complex triad diagnostic](spatial_zone_replay/shear_triad_phase.py); on local archived shift-feedback paths run with TRIAD_DONORS=192 and both shear32/shear32half, then caps 384 and 768 on shear32; cap384 both normal/half also provides the actual source replacement ledger. The current script includes this additional derivative diagnostic for all caps; the archived 768 output was from before enabling it. [Numerical JSON](spatial_zone_replay/shear_triad_phase_results.json) includes exact source SHA, full contractions, selected open/closed signed coverage, phase factors, actual lag diagnostics, original failures, and TG channel correlations. Recurrence of a phase is a hypothesis; actual (5) and the strict cumulative phase-geometry deficit (3)–(4) identify its real proof target. Global regularity remains OPEN, protected ¾D₃ untouched.
