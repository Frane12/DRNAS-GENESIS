# DRNAS — shear 64³/96³/128³ spatial ladder
30 December 2026. **Same physical mechanism across the ladder; strict full-field spatial gate FAIL; GLOBAL REGULARITY OPEN.** Follow-up to aec943aa and 033e8f10. No new reserve, no use of protected 3/4 D3.

New archive https://github.com/Frane12/DRNAS-GENESIS/releases/download/zadom/DRNAS-1798655717550-128x3-1798655783505.zip — downloaded SHA256 198e7372aab3e2d50506d2b79beb80032145af9fb976664f2cc6f7f6dc054d12 verified. N128 scene=6, ν=.004, seed=0, fresh start, actual dt_divisor=2, 838 steps to t=4.044390602443732, history 839 rows (records excludes initial row). All 839 quality masks zero. Median dt .00484417829, max .00502348111. Three complete critical fields plus terminal, no record_fields.csv and no saved t=0 field. Archive events associate field_1, field_424, field_774 with the actual step and time. No fictitious initial hash: independently generated the known analytic initial field u0=(sin y+.12 cos z,.12 sin z,cos x+.12 cos y) on N128 positive faces. E=.5108, Z=.510697440816 (native log .510697400343). Independent conservative MAC FP64 RK4 first step at .0048802926734891 differs from actual saved field_1 by relative L² 3.96e−8, verifying the same physical configuration to FP32 precision, not claiming identical solver trajectory.

## 1. Matched scalar time ladder
Use half-norm Z in history. New data interpolated at t=4 between actual steps 828 (3.9990690643) and 829 (4.0036060963). Do not compare its later terminal field to t=4.
| diagnostic | 64³ base | 96³ base | 128³ half |
|---|---:|---:|---:|
| Z(4) | 2.203325152 | 2.213074891 | 2.216655497 |
| E(4) | .475217794 | .475120068 | .475085352 |
| first doubling t | 2.078032181 | 2.074676241 | 2.073506992 |
| second doubling t | 3.765479293 | 3.754145166 | 3.750091740 |
| Y' crosses negative | 3.950673777 | 3.926523690 | 3.924345562 |
| Y(4) | .690316030 | .694086854 | .695866008 |
| Y'(4) | −.008095737 | −.013060534 | −.013657232 |
| H(4) | .071098556 | .070858442 | .070810828 |
| max vorticity(4) | 4.90736755 | 4.76668909 | 4.71439182 |
| B_G(4) | .659342526 | .661069075 | .661734478 |
The 96³ half-step controls in 033e8f10 match the 96³ base scalar values closely, so the change on N128 is predominantly spatial for these diagnostics, although N128 has no independent same-grid dt/2 vs dt/4 check. 96→128 Z difference .162%, smaller than 64→96 .44%. Curvature turns negative consistently, while actual enstrophy is still growing: no peak Z yet. At N128 actual endpoint Y=.69507677, Y'=−.02195047, pressure signed +.01482760.

## 2. Entire signed normalized curvature ledger at matched t=4
Trapezoid actual time integrals H0+∫Y'/(2Z²), include fractional last step. Keep all signs, no duplicating history/records.
| channel | N64 | N96 | N128 |
|---|---:|---:|---:|
| stretch | .770520096405 | .771940388728 | .772444018323 |
| pressure iso | −.070165567434 | −.071380620147 | −.071819592021 |
| pressure aniso | .069631770783 | .071233103349 | .071813974109 |
| visc omega | −.036913241140 | −.037657236408 | −.037924076939 |
| visc strain | −.000139884858 | −.000071513896 | −.000042423110 |
| −D' | −.063493340143 | −.064020845411 | −.064233456251 |
| R_center | −.007010912352 | −.003118999214 | −.001755372564 |
| R_mac | .004744458037 | .001975651781 | .001082289689 |
| pressure subtotal | −.000533796652 | −.000147516798 | −.000005617912 |
| cancellation fraction | 99.61816% | 99.89656% | 99.99609% |
N128 independent aggregate .661734507816 differs from partially interpolated B_G by 3.00e−8. **Critical caution**: cancellation becomes spectacular on this grid, but the tiny *negative* pressure subtotal is not established as continuum sign or exact zero. Simple noncertifying N^(−2) Richardson extrapolations of the signed subtotal using successive pairs are +.000161507 and +.000176824. The residual sign is therefore not robust to spatial discretization. This is precisely why one cannot assume universal pressure braking or remove it from the proof. At all three grids the actual late negative curvature is largely the joint viscous contribution and D' opposed to stretch, with late positive instantaneous pressure. The sign of total signed Y' is robust in sampled data, not each tiny balance.

## 3. All four N128 full fields independently recomputed
Same independent MAC FP64 evaluator from 5272077, no input smoothing or projection. Direct full gradient pressure relative discrepancy ≤2.61e−7, maximum |Y'−archive| 4.34e−8 and |Y−archive| 7.49e−8. All four raw hashes calculated directly (not provided by archive record_fields manifest):
- field_1.f32: f730375086d3e1a365268e72395c9083a8782c52990611d99794e99e51178889
- field_424.f32: 424552e8967f64bfd042ebab48a793dac6c9c9f23d8d65ff92685b17d78a31db
- field_774.f32: 876ee6e847ae057d54e773588f33a6dd87c55b264716846990c18d0d334142bd
- state.f32: e07d352d0204afee1ccdfe829d3ab00cefa692712a9bf97aabe071a5b011ef13

Fixed |k|≥16 recipient, actual low-low/mixed/high-high contractions with native L:
| step | t | high self−D_H | high total−D_H |
|---:|---:|---:|---:|
|1|.00488029|−3.4024e−11|−3.4000e−11|
|424|2.0754133|−1.08190e−7|+5.73362e−7|
|774|3.7524795|−.002756885081|+.002870338184|
|838|4.0443906|−.005945855821|+.005555810879|
Terminal LL→H=.0103873832133, mixed→H=.0011142834875, all-high net +.005555810879. Thus at both sampled records and later, high self is damped while the total high receiver remains genuinely fed. Same sign on N64, N96, N96 half and N128. No claim permanent regeneration or universal bound.

## 4. Cross-grid fields at common record-neighbor times
N128's exact saved field at step 424 and 774 compared with independently native-tangent cubic Hermite interpolation inside the N96 base AND half record brackets. Align staggered faces in physical Fourier coordinates, remove ambiguous Nyquist only, zero-pad to N128, use H^s norm relative to N128. No arbitrary physical translation and no extrapolation.
| common t | compared to | H0 | H1 | H2 |
|---:|---|---:|---:|---:|
|2.075413299|96 base|.000349724|.000495865|.001002745|
|2.075413299|96 half|.000349941|.000496125|.001003889|
|3.752479510|96 base|.001890892|.006048375|.023142297|
|3.752479510|96 half|.001891054|.006048945|.023144624|
At first record matched fine Hermite-vs-linear H2 diagnostic 5.85e−6; second 1.46e−5. (Base corresponding values 1.99e−5 and 2.75e−5.) Omitted Nyquist H2 norms of base/half/128 at second record ≈.0043838/.0043832/.0001633. The relatively small interpolation discrepancies cannot justify exact continuum bounds. Prior 64→96 relative H2 around first/second record at nearby matched times 2.08/3.765 was .002821/.070343, compared with .001004/.023145 here. This substantially improves the observed gapped spatial comparison without meeting strict 1e−6. They are not exactly the same times as the earlier 64→96 comparison; do not infer a certified convergence rate.
At second record N96-half→128 squared H² difference by frequency:
| band | error² share | local relative H² error |
|---|---:|---:|
| 0–2 | .00959% | .001108 |
| 2–4 | .21470% | .001692 |
| 4–8 | 5.67684% | .008450 |
| 8–16 | 39.02657% | .042108 |
| 16–32 | 49.23510% | .144578 |
| ≥32 | 5.83721% | .653307 |
94.10% of the squared H² discrepancy remains at |k|≥8. N128 no exact t=4 field and N96 no exact t=4.0443906 field, so no fake endpoint match. Strict spatial FAIL despite zero numerical quality masks. Require matched full snapshots and tighter spatial resolution (plus temporal control) for actual high-frequency quantitative bound. No claim continuum PASS, no 3/4 D3 debit.
