# DRNAS — NEMESIS: stvarni visoki samoizvor, potpuna udvostručenja i nepovoljni kontratest
31.12.2026. **NUMERICAL_ONLY / REFINE_REQUIRED; GLOBAL REGULARITY — OPEN.** Companion to [CORE/GENESIS helical Gram gate](MIDDLE_CORE_HIGH_SELF_RECORD_HELICAL_GRAM_GATE.md). Independent replay of existing full periodic trajectories; no synthetic scalar history. Preserve original failures and distinction between actual high storage derivative and high self Q. All source/field hashes and reproduction code stored below. No use of ¾D₃.

## 1. Independent reproduction of late TG/MID-MM-CYCLE
Read all 17 N128 native full signed space/spectrum tensor samples from their five committed parts. Reassemble original raw JSON row strings without numeric serialization; SHA256 06027408314bf97ac47fc0b11ab931caf7299370d439d06ce2bcaf83c9ab9e38 (599205 bytes), matches original manifest. Sum all source and receiver zones before applying receiver spectral orthogonality. Let H denote fixed numerical |k|≥16, retain same native pressure, all nine ordered donor pairs and actual diagonal receiver H,H. Integrate with the same trapezoid on [35.0953855,38.9353855]:
    all nonlinear high receipt     +0.010379694428762609
    HHH nonlinear self alone       +0.000015968370908661488
    common high viscosity          −0.010110010955359676
    all receipt minus viscosity    +0.000269683473402932
    HHH self minus viscosity       −0.010094042584451018
    mixed high receipt             +0.010363726057853950
Self net negative **17/17**, sampled min −.00304685564, max −.00240793369. Actual endpoint high storage change +.00027095557 (quadrature defect ≈−1.2721e−6). This does not certify continuum convergence or a complete total-enstrophy doubling; the late TG window is not a record front. It independently reproduces precisely the two requested values. Pressure included in the original CZ and projected field, not a separately removed force.

## 2. First two actual complete shear enstrophy doublings, five independent replays
Use the original periodic [0,2π]³ scene 0 shear histories, ν=.004, from **original t=0** raw record_0. Source [joint_x_rho/results.json](../joint_x_rho/results.json), source commit 45e779e7d2d652e185cf6126b174a1f84f76761a, raw reference 933f5dd77a00935e592962993bbd3b786add044c; N32 and dt/2 inputs from shift-feedback manifest. Original raw histories and checkpoints checked by SHA256; see result JSON for every SHA, record indices and dt vector hash. All original stored dt, including last bisection overshoot, retained. Convert archived full-gradient-squared convention to Z=1/2||∇u||²; spatial mean only, periodic. Thus exact target R₀=.5108, R₁=1.0216, observed endpoint crossing overshoots at most 2.41e−7 in native full Z. Existing archived first-hit bracketing is finite discrete sample data, not an exact continuum hit.

Independent FP64 spectral SSPRK3 replay using u×ω, reality weights, native wavevector cutoff and Leray projection. No forcing. For each frozen per-record cut K_j=K₀2^(2j/5), contract F_v from the filtered v only, and original full F on the same high receiver. Distinguish:
    Pself=〈Lv,F_v〉, Dhigh=ν||Lv||²,
    Pother=Pfull−Pself (all other GLOBAL triad positions),
    Yhigh=〈Lv,F_full〉−Dhigh (true high storage rate at fixed cut),
    Yfull=Pfull−Dfull.
No substitution of one observable for another.

|run|t1|t2|number of replay steps to record2|negative full Y / below-R sampled nodes j0|
|---|---:|---:|---:|---:|
|N32 dt divisor2|2.0719960666|3.7462590490|209|1 / 1|
|N32 dt divisor4|2.0719956796|3.7462571399|417|2 / 3|
|N64 normal|2.0719956971|3.7448119924|219|1 / 1|
|N64 half|2.0719951461|3.7448103345|437|2 / 3|
|N96 normal|2.0719952418|3.7448099008|323|2 / 2|

Second record has no sampled negative total Y or below-start nodes in all five. Both signs/falls on first preserved, not reset to last rise. All replays reproduced within-grid archived checkpoints: relative H² max 3.0532e−15, full-Z max 6.3861e−13, full-Y max 1.466e−13. This is reconstruction of archived discrete evolution, not a spatial convergence PASS. Retain the original strict H² gate **FAIL**: N64 normal vs half [0,1.25213e−6,1.78045e−5], N64half vs N96 common cube [3.79e−14,1.81449e−5,.0156274], tail .0294468. No threshold relaxed.

### Actual S_j from trapezoid, exact target denominator
Entries in each array ordered by K₀=1,1.5,2,4. The archived observed denominator corrected by its explicitly saved ratio to the exact target R_j.
|run|S₀|S₁|
|---|---|---|
|N32|−.01377660, −.01845573, −.01859798, −.00116205|−.03860758, −.10678456, −.09140212, −.02430947|
|N32 half|−.01377637, −.01845441, −.01859661, −.00116168|−.03860609, −.10678255, −.09139992, −.02430785|
|N64|−.01377635, −.01845550, −.01859775, −.00116203|−.03856825, −.10677795, −.09173104, −.02563720|
|N64 half|−.01377614, −.01845430, −.01859649, −.00116169|−.03856691, −.10677613, −.09172897, −.02563557|
|N96|−.01377620, −.01845463, −.01859684, −.00116179|−.03857079, −.10678018, −.09173294, −.02564474|

All **40/40 integrated S_j negative**, including both temporal rules (Simpson as control). Full Yfull/R trapezoid error vs 1 max 3.632e−6, Simpson error max 8.13e−7; neither is a global numerical certificate. At N96 cumulative Σ|S_j−1| over its two records = 2.05234699, 2.12523481, 2.11032978, 2.02680652 respectively. Every other run's exact signed values and absolute differences recoverable from [full JSON](spatial_zone_replay/high_self_shear_replay_results.json). These finite periodic results do not contradict the R³ summability theorem, which does not say finite early S_j must be near one or impose these torus constants.

For N64 half at K₀=1 (exact denominator, rounded):
|record|Pself/R integrated|Dhigh/R integrated|Pother/R integrated|Dlow/R integrated|actual high growth/R|
|---|---:|---:|---:|---:|---:|
|0|+.01822331|.03199945|+1.02652397|.01274850|+1.49158943|
|1|+.11336583|.15193274|+1.04197683|.00341076|+.98410401|
This is explicit distinction between negative self Q and positive actual high reception; mixed high receipt and low-output returns are not ignored. The Pother column is signed globally, rather than only mixed high receiver. The latter is Yhigh−S, also recoverable. All terms belong to one physical same-history ledger.

## 3. Actual localization and helical moments on the same record fields
On archived endpoint fields use the cutoff belonging to the record just ended, K₀=1, K₁=1.31950791. At a single snapshot classify top quintile by |ω_v|²/2 (threshold ≥80th percentile; retain ties). Evaluate true raw stretching density ω_v·∇v ω_v and ν|Lv|², as spatial means. This is NOT a full local gradient-storage derivative or a material moving-zone replay. Local pressure/transport/interfaces are needed for that derivative. It nevertheless identifies a real spatial distribution of self work, with the complement counted.

|mesh/record ended|top fraction of high enstrophy|top P|top D|top P−D|complement P−D|global Q|
|---|---:|---:|---:|---:|---:|---:|
|N64 half/0|.479732|.00472009|.00270290|+.00201719|−.00936625|−.00734905|
|N96/0|.479738|.00474132|.00269139|+.00204993|−.00939899|−.00734906|
|N96/1|.558005|.08686576|.03857596|+.04828980|−.10646226|−.05817246|

The actual high concentrated region is locally positive even while the total high self contraction is negative. The surrounding zones cannot be assumed passive, nor can a localized positive source be mistaken for global self-sustaining HHH. N32 half also has same signs at snapshot 0. No causality inferred by dropping complement.

Compute U,G,A,C,J and D_H via exact Gram projection from the analytic report. Raw field axes and vector components stored reversed xyz→zyx; curl is a pseudovector, so use physical −i cross(k,v) for helicity C,J; both cross operations reverse in the rotational force, giving the original projected vector F. Gram and squared measures invariant under this handedness. Values, T³ mean convention:
|mesh/record ended|normalized Gram det/(UGA)|β²|γ|κ|Q|
|---|---:|---:|---:|---:|---:|
|N64 half/0|.31382004|.31382114|.15229517|.08531521|−.00734905|
|N96/0|.31382008|.31382118|.15229513|.08531519|−.00734906|
|N64 half/1|.39283375|.39287282|.15681174|.09828403|−.05815585|
|N96/1|.39297543|.39301451|.15679820|.09829327|−.05817246|

Numerical identity |det/(UGA)−β²a₀²|≤2.23e−16. Full raw moments and a₀²,a₁² in JSON. No R³ Fourier constants imposed on this periodic lattice. Here Gram is not concentrated near zero and orientation κ is nonzero, but viscosity wins; the analytic exception criteria are necessary, not sufficient.

## 4. Adversarial finite N320 near-unit self test on actual original accepted first record
Use authorized original release `drnas-accepted-first-doubling-52281715495/refined-first-doubling-N320-primary.zip`, exactly 87459843 bytes SHA256 0607aac186e4c5ca20ace438048ebd4ce31320508b5e7c18b55f995fe3578c06. All 15 saved Fourier field SHAs individually pass (see JSON). Physical lattice (3,4,2), reduced shape (112,84,168), actual ν=1e−8, t=0→.06079715862989426. R=674.125032 and Z_end=1348.2500641868103 in correct half-enstrophy convention. Preserve all original actual full field phases and pressure projection. No new replay from t=0; sampled field-only diagnostic. Original accepted primary gate relates to original matcher, NOT this new 15-sample self diagnostic. **REFINE_Q**.

|K₀|S₀ trapezoid|S₀ Simpson|actual high growth/R Simpson|
|---:|---:|---:|---:|
|2|1.0012196049|1.0000031118|1.0000032532|
|4|+.0000059626|−.0001319620|1.5511957614|
|8|+.0001004511|+.0000975851|.5803745857|
|16|−2.23955e−8|−1.91647e−8|.0535370242|
|32|−1.86657e−11|−1.64279e−11|.0002021627|

Full actual Y/R trapezoid 1.0012197414, Simpson 1.0000032484. No negative total Y or below-start at these 15 sampling nodes (no claim about intervals between them). Same field with K₀=2 is **genuine active-cut near-unit finite example**: it removes NONZERO but tiny low shell k=2, A_low≈2.56e−4, U_low≈1.6e−5 (fraction ≈1.6e−7), Z_low≈3.2e−5 compared with R≈674.125. The numerical near-one is expected when almost the whole field remains. K₀=4 removes the meaningful lower interaction and Q_self is almost zero; its sign changes under quadrature, while actual high growth remains large. Thus S≈1 at one record cannot establish persistent high-self regeneration. This is an adverse test, not a hypothesis selected to delete all unfavorable fields. Actual finite recurrence at multiple higher records not demonstrated, much less infinitely many. A trivial periodic control K₀=.5 on shear has BOTH cutoffs below lattice fundamental 1 and v_j=u; integer scaling of a periodic resolved trajectory moves lattice fundamental, so finite near-one by inactive cuts is not evidence. No extension of that lattice argument to R³.

## 5. Reproducibility / gates / next target
- Exact independent SSPRK3 replay and recorded (not interpolated) Gram/density endpoints: [script](spatial_zone_replay/high_self_shear_record_replay.py). From directory containing the archived runs, pass `shift-feedback/shear32 shift-feedback/shear32half shift-feedback/shear64 joint-rho/runs/shear_64_1 joint-rho/runs/shear_96_1`. The updated script also exposes inactive K₀=.5 control and exact target normalization, without implying a separate executed run for that control. Original printed values and exact-denominator rescaling both preserved in JSON.
- N320 sampled spectral reconstruction: [script](spatial_zone_replay/high_self_n320_sampled.py) and [full integrals and field hashes](spatial_zone_replay/high_self_n320_sampled.json); pass original local ZIP. Source lattice reader sustavi_4_0/activation_audit/audit_n320_spectral.py.
- [Shear results, source/field hashes, exact time-vector hashes, full trapezoid/Simpson and local/helical data](spatial_zone_replay/high_self_shear_replay_results.json). Python 3.12.16/NumPy2.3.5/SciPy1.17.0, Linux x86_64; replay FFT worker1, N320 sampled worker3. Independent agent performed calculations read-only, root archived equivalent reproduction code and output. No user file mutation or new public release.
- Preserve distinct status: within-grid replay arithmetic confirms records, discrete sign robustness good for 40 tests; strict H² convergence FAIL on shear; N320 new self quadrature REFINE_Q; TG late case REFINE. No continuum or global regularity PASS.

Next analytical focus: actual repeated high self force alignment against the two-invariant Gram residual, its concentration, and signed memory from §4–7 of the companion analytic report. An asymptotic deficit must be derived from the same full PDE, not from finite shear/TG negative S or from a favorable instantaneous helical diagnostic. ¾D₃ untouched.
