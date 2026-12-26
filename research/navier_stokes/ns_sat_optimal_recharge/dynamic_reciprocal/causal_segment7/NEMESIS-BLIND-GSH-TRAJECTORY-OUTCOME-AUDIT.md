# Blind new GSH field panel: independent audit of 12 completed simulation jobs
Source run 51931893056, all 13 workflow jobs SUCCESS, including initial-only forecasting job. Forecast artifact SHA 0762e9a8ca51462eb04347cb49268b7a835d8edf6710e8a981da89d04816f44d; all simulation done logs match. Protocol frozen 07c91b9e... actual initial forecasts 579b6626... . No refit. Raw emitted BLIND_TRACE/BLIND_DONE JSON for all jobs attached (not arbitrary interpolations). Four initial fields, three numerical lanes each. ALL trajectories actually stopped at accepted-stage spectral-capacity prethreshold, none reached .6. These are resolved-prefix numerical results; no proof of absence beyond stop.

## Event outcomes at strongest N48 sampled lane, six predicted event types
| field | event | frozen window | sampled outcome | refined score |
|---|---|---|---|---|
| 02 | pressure | [.115626,.192710] | [.14,.15], linear .1441059193, −→+ | HIT |
| 02 | nonlinear self | [.137905,.229842] | [.24,.25], linear .2408838627, −→+ | MISS timing |
| 02 | direct viscosity | [.221853,.369755] | no strict sampled crossing by .386 | MISS elapsed forecast window, full-horizon occurrence censored |
| 03 | nonlinear self | [.365060,.6] | accepted only .353 | UNRESOLVED before window |
| 04 | pressure | [.057121,.097121] | no strict sampled crossing by .382 | MISS elapsed forecast window, full-horizon occurrence censored |
| 04 | nonlinear self | [.102795,.171326] | [.14,.15], linear .1467027235, −→+ | HIT |
The original script's score unresolved_censored for both elapsed-window misses refers to full .6 horizon, but the stated forecast was already falsified on its own frozen time window. We distinguish that explicitly from seed03 where the window had not yet begun. Empirical sampled sign crossings only; absence of crossing between observation points is not rigorously certified. All six abstentions have no sampled event in accepted intervals; abstention is not success. Do not count three numerical replicas as independent forecasts.

## Control validity
All four nominal primary N32 dt=.004 rejected CFL to .002; N32 half was .002. They do NOT constitute an independent dt/2 test. N48 nominal .002 rejected to .001; same observable brackets for two hits, but joint change of space and timestep confounds time convergence. Parent asked new N64 independent .001 and .0005 lanes, with accepted N48 continuation separately. 
| field | N32 primary/half stop | N48 stop | max shared-grid scaled pressure/self/viscosity discrepancy N32 half vs N48 |
|---|---|---|---|
| blind-GSH-04 | 0.154 | 0.3820000000000002 | 0.000833515585449196 |
| blind-GSH-01 | 0.152 | 0.36700000000000016 | 0.001918085339448893 |
| blind-GSH-02 | 0.168 | 0.3860000000000002 | 0.0017934605010355709 |
| blind-GSH-03 | 0.17200000000000001 | 0.35300000000000015 | 0.0015022968846231041 |
N32/N48 interpolation hit roots: pressure02 .1441578264→.1441059193 (difference 5.19e−5), self04 .1467533598→.1467027235 (5.06e−5). Sample brackets remain .14–.15, not certified decimal roots. All 12 actual max tail <=4.25e−5 at accepted stops. Energy residual <=2.69e−12, sampled gradient identity residual <=1.03e−14; material gradient discrepancies grow late e.g. seed01 N48 .02278, so conservation alone not proof of full resolution. JSON contains all lanes and convergence data.

## Signed trajectory physical diagnosis of failures (sampled values, not derivative identities at later times)
- Seed04 pressure: initial +.5717204, slope −7.413327; at .08 +.1705458, .10 +.1260435, .14 +.0932995, .15 +.0954320, .38 +.6607113. Genuine rebound of positive pressure contribution before zero; no instantaneous/tangent linearity. On same path self −2.444459→+.0500697 at .15 (hit), viscosity stays negative and strengthens after early weakening: −.81309 at .07, −1.25888 at .38. Net Gamma' −2.71308 initially, +.03863 at .20, +2.25701 at .38. Pair actually expanding (b−.2044 to −.1622), not axial compression. Total global H becomes positive late; not an event forecast target. 
- Seed02 self: initial −5.6162165, initial slope +30.543913 predicts .18387; actual .18 −1.142635, .22 −.377287, .23 −.194933, .24 −.015609, .25 +.160988. Near event sampled slope ≈17.66 rather than initial ≈30.54, hence delayed first crossing. Pressure becomes positive near .144 (hit) and grows, but direct viscosity remains adverse. Initial visc −1.319698, slope +4.461390; at .18 −.972647, .22 −.996499, .37 −1.389691, terminal −1.465139. Favorable weakening reverses before zero; net Gamma' crosses positive between .23,.24 even before self crossing because pressure offsets viscosity. Pair expands throughout. Thus independent component event timing requires full nonlinear evolution; first derivative at t0 cannot control later curvature.
- Seed03 self censored: −2.109991→−1.063628 at .353, slope already slower than initial forecast, but unresolved before forecast interval. Cannot infer a later event or miss. Seed01 abstentions: pressure initially +6.152116 with positive derivative yet eventually declines to +1.124687 at .367; self grows to +21.04303, viscosity becomes more negative. An initial derivative sign does not prescribe later tendency. No observed strict sign crossing on accepted prefix.
These are empirical signed decompositions, not enough to assign exact causal derivatives without reconstructing full pressure Hessian/material jets later. The blind predictor is falsified as universal. No threshold tuning, no discarded misses, no unsupported continuum claim. 3/4 D3 untouched.
