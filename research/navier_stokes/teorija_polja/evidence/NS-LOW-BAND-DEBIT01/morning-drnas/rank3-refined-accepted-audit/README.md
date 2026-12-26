# Rank-three refined continuation — independent accepted-prefix audit

GitHub run 51557201054, head `e13338cce09dd6c8f6ce8e713d62421333eb252b`. All 4 Actions jobs concluded SUCCESS (artifact/report completion), but **all 4 numerical trajectories stopped at the spectral gate**, not their requested t=.2. Independent ZIP length/SHA-256 and every manifest payload verified for 4 artifacts (4 payload/5 files each). Only accepted physics rows included here; rejected rows preserved by original artifact and only gate metadata is extracted here. No new time integration, no automatic rerun. Source scopes are refined embeddings from already accepted N48 t=.05 states; not independent refined initial-prefix integrations.

## Last eligible and first rejected gate

|case|grid,dt|artifact ID|last *preserved accepted* t|first failed gate t|failed tail_D|
|---|---|---:|---:|---:|---:|
|low (nu=67/116700)|128,.00025|17755858329|.08|.08975|.0001077637937940|
|low|128,.000125|17755867749|.08|.089625|.0001036986906276|
|visc (nu=.05)|96,.0005|17755538869|.08|.0865|.0001003624267561|
|visc|96,.00025|17756418944|.08|.0865|.0001003623904430|

Code tail uses Chebyshev-coordinate modes max_i |k_i|>=ceil(.8*cut), not the separate N192 radial tail policy; cut42 for N128 (tail starts coordinate34), cut31 for N96 (starts25). Required tail_D<=1e-4; all fail only this condition among reported gates (B_out much smaller than1e-4, CFL limits, energy residual and full-tangent residual within allowed bounds). Cheap tail tested every integration step and triggers the padded full diagnostic. Last **saved accepted diagnostic** is at .08; do not treat an unpreserved step before failure, the rejected state or t=.2 as continuation anchor. Gate is numerical/spectral, not physical blowup or shutdown. See exact per-lane checkpoint name/hash/digest and source anchor hashes in manifest.

## Matched time refinement and full-field checks

Both viscosity cases have 6 accepted rows per lane; 5 common accepted times per pair. Primary vs half time-step low N128 max absolute H error 3.87e-7 (relative4.23e-11), H′6.98e-6 (relative4.60e-11), Q8.83e-9, J6.60e-15. Visc N96 max absolute H error 2.70e-6 (relative3.50e-10), H′5.35e-5 (relative5.50e-10), Q3.83e-9, J1.48e-13. Pressure/strain/viscous derivatives agree to high precision on these matched samples. This is **matched time refinement at the same spatial grid**, not proof of convergence in spatial cutoff beyond the gate; two viscosity cases are distinct physical evolutions and not spatial refinement pairs.

All four last accepted NPZs independently loaded and the full retained periodic velocity (norm=forward) reconstructed on 4*cut+2 padded grid. Recompute E,Z,A,B,P,D,H,Q,Q′,K, Chebyshev tail, B_out, pressure Hessian, strain, viscosity and D′, plus independent H′ pairing with full velocity tangent. All reported fields agree with archive to max scaled absolute error 2.54e-15; exact zero mode-mask leak, normalized divergence <1.2e-31; independent H′ signed decomposition vs direct rotational tangent difference <=8.74e-11 absolute on H′~1e5. Stored cumulative J/E_loss metadata agree exactly (not recomputed trajectory from one snapshot).

## What the actual physical record does

Use Z=||omega||², E=||u||²/2, H=P-D, Q=2EH/(nu Z²), K=H−nu Z²/(2E), Phi=H_+/(2 Z²). Differentiating gives K′=H′−2nu ZH/E−nu² Z³/(2 E²), (EH)′=EH′−nu ZH, (EZ)′=2EH−nu Z²=2E K and Phi′+2J′=H′/(2Z²) for H>0. All the quantities use the original fields and existing ledger, not a new independent reserve. Recomputed Q/Q′ and H′ signed sums match. Each preserved H remains positive; every preserved K is a new strictly larger **sampled** record relative to prior accepted rows in this suffix. Neither pair has an H-positive→negative→positive refill or K crossing. A positive/negative Q′ transition is not a physical refill or H shutdown.

|quantity|low128 half t=.05 → .08|visc96 half t=.05 → .08|
|---|---:|---:|
|H|5239.48519 → 9156.06991|4780.22809 → 7716.13767|
|K|5237.53161 → 9152.52126|4614.17183 → 7427.88993|
|K′|114744.76249 → 151864.32280|94681.68516 → 91434.67610|
|EH|1157767.73 → 2022990.54|1043935.45 → 1669157.96|
|EZ|270974.08 → 365150.27|263023.87 → 341632.48|
|Q|2681.99307 → 2580.15716|28.78680 → 26.76912|
|Q′|12907.72688 → −14371.86001|121.37560 → −195.81201|
|J|.0003226155 → .0008453192|.0002828690 → .0007275068|
|Phi′|+.00838974 → −.00932905|+.00740166 → −.01075028|
|Phi+2J|.00238731 → .00336676|.00221344 → .00300186|

Low H rises +74.751%, K +74.749%, EH +74.732%, EZ +34.755%, while E falls only .01107%; visc H rises +61.418%, K +60.980%, EH +59.891%, EZ +29.886%, while E falls .94590%. **Sampled Q′ crosses positive→negative** low bracket (.06,.07), visc (.0505,.06), with both sampled Q maxima at .06 (~2744.545 and29.23359). However H′>0 and K′>0 at all accepted anchors, Phi+2J continues increasing. Falling Q and Phi reflect normalized production efficiency, not cessation of actual growth/product records or a universal quadratic brake.

At t=.08 full H′ terms (paired half-step lanes, independently reproduced):
- low: +144639.92769 strain +7922.88513 pressure −205.315745 visc −414.518735 D′ = +151942.97834.
- visc: +134384.40847 strain +6916.991479 pressure −15578.35698 visc −28549.82955 D′ = +97173.21342.

Pressure is **still positive**, although declining from ~15065.54/~14532.75 at .05; strain grows and viscous terms oppose growth but have not dominated. This is not a pressure sign crossover or full H′ reversal. Raw viscosity is stronger in physical visc lane, different initial source due to earlier trajectory.

## Reproduction and follow-through

Original artifacts are the durable raw source; keep last accepted NPZ per lane, not rejected fields. All hashes and paths in manifest.json; readout metadata with exact accepted source rows in native-readout-inputs.json. The two Python scripts run only reads/diagnostics (no time evolution): verify-artifacts.py takes JSON list of authorized artifact download URLs, exact ZIP lengths and hashes; accepted-native-readout.py takes the native-readout JSON list with URL added. Retain all source metadata. Next investigation is a targeted spatial refinement from exact t=.08 accepted source(s), not extension of underresolved rejected suffix and not an automatic rerun by this audit. No global proof, arbitrary refill, permanent brake or t=.2 attainment is claimed.
