# H12 CLOSURE40 — targeted continuation
14 December 2026. Research only; initial H12 and both original donor score thresholds unchanged. H12 seed 417150, 5 conjugate pairs, K=6, nu=1/200, amplitude=2/25, T=50/9. T^3, not R^3. Parent: CORE COMPOSITION39.

## Full residual comparisons
For e=u-v, f=v_t+nu A v-N(v), a=||e||, b=||grad e||, D=||Ae||, preserve the existing norm and square barriers from ADAPT36.
The alternate L2 comparison uses <e,-f> <= ||f||_{H^-1} b and Young with theta nu:
(a^2)'/2 <= [g-(1-theta)nu]a^2 + ||f||_{H^-1}^2/(4 theta nu).
For H1 split f at fixed integer cutoff L:
(b^2)'/2 <= [CG g+shift(R,(1-theta)nu)]b^2 + m A_i^2 + R ||grad f_low|| + ||f_high||^2/(4 theta nu) whenever b<R.
The full residual includes all convolution outputs; no error is reset. Theta in {1/8,1/4,1/2}; old bounds remain candidates; the smallest strictly valid upper endpoint is carried. A new weighted support heuristic sums residual ranking with remaining linear amplification. The rank is only a selection heuristic, not a proof premise. At T the two unchanged scores must be strictly <29/250.
[Closure40 code](../evidence/CORE-H12-CLOSURE40/closure40.py) · [CI](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49237643628).

## First completed outcomes
- 320 modes, 128 reference cells: 14/128, same as ADAPT36; selected H1 methods norm=6 and square=8, no split variant chosen. Failure on cell15, incoming b=.05257231858487301. Job 151476264912.
- 320 modes, 256 reference cells: 31/256 = 15.5/128, through 775/1152. Incoming b at failed cell32=.09027824560167104. Selected norm=9, square=29. Job 151476264590. Neither beats the prior 15.75/128 scalar-only subdivision diagnostic. Three other configurations still running at this snapshot; no score or new coverage claim.
- COMPOSITION39: all nine CI jobs executed successfully. That is execution, not H12 closure.

## Local independent numerical full horizon
Reconstructed the initial integer lattice from frozen seed using the same rounding rule. Fourier-Galerkin RK4, strict 3 max_i|k_i|<n, Leray projection. No forcing. All retained nonlinear interactions, no continuum tail enclosure. Separate timestep and spatial refinements. Numerical Zdot and rhodot are negative at all sampled steps on every grid.
|n|steps|E(T)|Z(T)|rho(T)|outer retained shell J fraction at T|
|---:|---:|---:|---:|---:|---:|
|32|128|.00292770556639908|.03422090692029147|11.68864359621426|.14661844|
|32|256|.00292770556391968|.03422090672309414|11.68864353875750|.14661844|
|40|256|.00291121955530084|.03309798330115936|11.36911272833871|.02258167|
|48|128|.00291229773517771|.03311847659205061|11.37194051006937|.00939684|
|48|256|.00291229773358899|.03311847649187864|11.37194048187678|.00939684|
Initial E=.014691377372328522, Z=.705214925421223, rho=48.001961119691074. Final Z spatial difference 40->48 at 256 steps ~.0619%, temporal difference at 48 ~1.00e-10 absolute. Outer shell diagnostic is not an error bound. No claim of rigorous full interval decay or passing the two donor scores.

## Phase-sensitive exact Fourier bound
For each of four time Bernstein controls, form exact Fourier coefficients of each real squared norm: ||S_v(x)||_F^2, |Av(x)|^2, ||S_Av(x)||_F^2. The supremum is bounded by c_0 + 2 sum_{k>0}|c_k| using conjugate symmetry, with exact integer convolution and upward integer roots. This retains genuine Fourier phase cancellations before taking norms and is independent of point sampling. Min with existing valid directional bounds. Use sqrt(2/3) times Frobenius bound for g and m to preserve trace-free operator and Frobenius premises. No guarantee that the bound improves; compare on unchanged H12.
[Phase40 code](../evidence/CORE-H12-CLOSURE40/phase40.py) and [workflow](../../../../.github/workflows/core-h12-phase40.yml).
At the initial snapshot this was not merged into main; no new frozen holdout or global regularity claim. Pending CI must be analyzed by certificate output, not merely success status.

## Later observed CI snapshot
320 weighted / 256: 31/256 (15.5/128), b=.09245750077989996 at failed cell32; job [151476265000](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49237643628/job/151476265000). Equal covered prefix, slightly worse terminal upper bound than fixed320. All three completed runs used only original norm/square H1 branches. Neither 480-mode result available yet. [PHASE40 launched](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49238538170), outcomes pending. No new H12 full certificate.

## First completed PHASE40 comparison
Job [151479186751](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49238538170/job/151479186751), 320 modes, 128 reference cells, fixed support: 15/128 through 125/192, first failed cell 16; previous fixed 128 result 14/128. At cell 15 the phase-aware / prior ratios for g,H,m are 0.83427639453, 0.70479789389, 0.74320123536. At end cell 14, b decreased from 0.05257231858487301 to 0.043800501324676354. At end cell 15, b=0.06334324400119488; the comparison used four scalar subdivisions there. The best earlier scalar-only diagnostic remains 15.75/128, so this is not yet a new overall record. Remaining two PHASE40 comparisons and two 480-mode CLOSURE40 runs pending at this observation. Execution success does not imply H12 certified.

## Second completed PHASE40 comparison
Job [151479187317](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49238538170/job/151479187317), fixed 320 modes, 256 reference cells: 32/256 = 16/128 through 25/36, first failed cell 33. At 31/256 (15.5/128), b=.06404163105416316 vs .09027824560167104 without phase geometry (29.06% lower); at 32/256, b=.10982336807031949, with 16 scalar subdivisions. Methods norm=10, square=37. This exceeds the earlier 15.75/128 diagnostic, but only covers 12.5% of the fixed horizon. Both original terminal donor scores remain unevaluated. Phase-aware 480/256 still running at this observation. Execution and partial comparison only; H12 remains open.

## Completed PHASE40 matrix and latest CLOSURE40 snapshot (14 December)
[Machine-readable CI summary with logged steps, phase ratios and reported artifact SHA256](../evidence/CORE-H12-CLOSURE40/ci-summary40.json). All three PHASE40 jobs and four of five CLOSURE40 jobs completed successfully. These are execution successes, NOT full-window passes. The log summary is not an independent replay of the archived rational traces.

| Method | Modes | Reference cells | Accepted cells | Equivalent original 128-grid cells | Time | First failed cell |
|---|---:|---:|---:|---:|---:|---:|
| CLOSURE40 fixed |320|128|14|14|175/288|15|
| CLOSURE40 fixed |320|256|31|15.5|775/1152|32|
| CLOSURE40 weighted |320|256|31|15.5|775/1152|32|
| CLOSURE40 weighted |480|256|35|17.5|875/1152|36|
| PHASE40 fixed |320|128|15|15|125/192|16|
| PHASE40 fixed |320|256|32|16|25/36|33|
| PHASE40 weighted |480|256|36|18|25/32|37|
| CLOSURE40 maximum |480|512|pending|pending|pending|pending|

Best completed result: 36/256 = 18/128, t=25/32=.78125, 14.0625% of T=50/9. No terminal donor scores; no complete H12 certificate. The 480-mode PHASE40 comparison ends at b=.07604159994762866. At 32/256, b=.035171286577085493 versus .10982336807031949 for PHASE40 fixed 320: approximately 68% lower, a joint support-size/selection comparison, not a pure phase-effect measurement. At 35/256, b=.05510848564135802 versus .08589260699503716 for CLOSURE40 weighted480; the phase-aware ranking can change the support, so isolate the phase-only effect with identical fixed support in a subsequent run. The same-support 320/256 comparison above provides the controlled phase comparison. The viscosity-split branch was selected three times in CLOSURE40 weighted480; retain it as an optional bound, not a universal improvement. The final 480/512 maximum-ranking run was still in progress at collection. [PHASE40 final job](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49238538170/job/151479187301) · [CLOSURE40 480/256 job](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49237643628/job/151476264877).

Integration status: submitted to main as research evidence, not proof admission. Preserve frozen HOLDOUT33 2/12, targeted full cases 6/12, and the separate LOCAL38 strict sign bounds. The longer H1 comparison prefix alone does not extend the LOCAL38 instantaneous Z' sign certificate. Next priority: fixed-support phase-aware full residual, remove artificial amplification in H1 error with a signed, dissipative error comparison and re-evaluate the original two donor scores only on a complete interval. No PDF, solver or proof-memory modification. R^3 OPEN.

### 14.12.2026. · CLOSURE40 final
CLOSURE40 5/5 CI executions completed. Last 480 modes / 512 reference cells (maximum ranking) covered 72/512 = 18/128, t=25/32, same endpoint as PHASE40 480/256. At that endpoint b=.14583076791872357 versus .07604159994762866 for the PHASE40 weighted480 reference (different reference/ranking, not an isolated phase-effect test). Both original terminal donor thresholds remain unevaluated. No new complete H12 certificate. [Final CI job](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49237643628/job/151476265110) · [SIGNED41 follow-up](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/49242077740) launched on a research branch; its outcomes are not yet admitted. R³ OPEN.
