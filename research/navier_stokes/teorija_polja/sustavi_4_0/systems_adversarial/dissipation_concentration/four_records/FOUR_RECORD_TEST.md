# Neovisni K5: četiri stvarna udvostručenja i uhvaćeni vremenski numerički slom

Base CORE 0.45 b913d499 + strogi triad gap 4b655300. Periodic 2π box,
nu=1e-4, same K5 opt09 E0=.5 Z0=4.89255963064659, all 7168 original
material labels carried by RK4. 270 sampled nodes in eight valid lanes
(64/96/128 native dt and dt/2; 160 from common third-record checkpoint
with two smaller steps). No future E* inferred. ¾D₃ untouched. Global OPEN.

## Result
Finest corrected 160³ continuation, dt=.000625 after third record:
|record|C endpoint|energy-weighted F|F_a|net log growth / optimized upper|P-tail|
|---:|---:|---:|---:|---:|---:|
|1|3.00968|14.110%|5.631%|0.569%|0.126%|
|2|3.62141|4.303%|2.381%|2.391%|13.129%|
|3|3.75339|9.725%|4.185%|5.038%|42.773%|
|4|3.53240|10.135%|3.492%|9.345%|62.242%|

The exact local optimized expression A=eta_+²/(54b), W=b(w−w*)²+
2eta_-w/(3sqrt(6)). Each record integral of C*dmu*(A−W)/nu² matches
log 2 to ~0.002 across all lanes with .025 sampling; Simpson/trapezoidal
differences reported in JSON. The unused optimization fraction is NOT
additional loss of energy. F_a is not monotonically decreasing:
recovery in round 3 is visible on each lattice. The optimization
fraction increases; no cumulative exhaustion established. The last
two rounds spatially REFINE (P-tail 43–62% even at 160³).
Volume-weighted nearly saturated determinant cone (local eta>0.95)
fractions 0.943%,0.885%,2.001%,2.368%, not universal limits.

## Numerical energy failure diagnosed using the same checkpoint

Unmodified 160³ dt=.005 first three record times
.253515293, .498329581, .611180998. E at third=.4983694135.
False fourth at t=.644866696 E=.5051749066 above E0; reject.
Replay from exactly the third snapshot (same 7168 material labels)
logs each accepted step and all four RK-stage powers:
stage power errors |<u,R>+2nu Z| at most ~4.3e-14.
At t=.635→.640, integrated signed stage power −.0000756115;
time integration defect +.0016150892; E .4988944532→.5004339309.
At .640→.644866696, signed stage power −.0001162597;
time defect +.0048572354. Thus the offending temporal update violates
energy balance although each stage's Galerkin vector field obeys it.
No inference about real continuum blowup.

Same third snapshot, dt=.00125: fourth t=.688111284, E=.4974955254.
dt=.000625: fourth t=.688101282, E=.4974972377.
No reset of fields or labels; earlier 160 path retains dt .005.
Fourth timing difference 1.00e-5; refined sampled E is decreasing.
Both reach 16 Z0, but not spatially converged. These are resolved
time controls conditional on the common third-record state.

## Full versus retained RHS (padded quadrature on exact same state)
At 160 third on 216³ quadrature: C=3.753155, eta=.363415,
(log C)' physical +1.88714, projected −.07473;
eta' physical +2.42274, projected +.00538. Pressure contribution
to (log C)' −2.23904. At fourth refined (dt=.00125),
(log C)' physical +2.83487, projected −1.09780;
eta' physical +16.12863, projected −.17738. Full and projected
global Z' agree because orthogonal complement is orthogonal to S;
local nonlinear quantities do not. This is same-state evaluation,
not continuum forecast; large projection error is REFINE.

Material zones: at 160 third, 5th-order padded interpolation with
same labels estimates Z in A/B/C=.04827/35.00298/2.86904,
global 39.14048, cubically weighted eta contribution
−.0000282/.346984/.001505; residual −.01495 versus global eta=.363415.
Fourth-zone measurements in archive. Late material quadrature REFINE;
B remains dominant on tested grids but signed fractions not exact.

## Reproduce
From archive directory:
g++ -O3 -march=native -fopenmp conc_native.cpp -Wl,-l:libfftw3_threads.so.3 -Wl,-l:libfftw3.so.3 -lm -o conc_native
./conc_native 160 .005 .9 .0001 3 c160
g++ -O3 -march=native -fopenmp conc_resume.cpp -Wl,-l:libfftw3_threads.so.3 -Wl,-l:libfftw3.so.3 -lm -o conc_resume
./conc_resume 160 .00125 .9 .0001 3 r160 c160_t061118.bin
./conc_resume 160 .000625 .9 .0001 3 rr160 c160_t061118.bin
Build conc_steps.cpp with same flags and run like conc_resume at .005
to reproduce faulty step audit. Run 64,96,128 using conc_native and
dt=.005/.0025. merge_resume.py, summarize_conc.py and plot_conc.py
reproduce summaries. pad_conc.py and zone_conc.py take snapshots
produced by the native runs. Snapshot arrays omitted; exact initial
inputs and all raw sampled diagnostics included. CORE 0.45 original
archive audit separately PASS (224 nodes, 134 jets); codex_audit.json.
PASS finite algebra/time controls and failure localization;
REFINE full spatial history and late material quadrature;
OPEN universal regularity and adaptive termination.
