# DRNAS — blinded 192³ forecast score and vector convergence
30 December 2026. **Prospective numerical prediction agrees closely, including direction of leading error; strict full-field spatial gate FAIL; GLOBAL REGULARITY OPEN.** Original blind lock unchanged: 113c7d682f4ae1919d09f07d26867b08cf15844a. No new reserve, no use of protected 3/4 D3.

Archive https://github.com/Frane12/DRNAS-GENESIS/releases/download/zadotsona/DRNAS-1798657883161-192x3-1798658255136.zip; downloaded SHA256 79164daffe81484b44e4e8f136e68ca8c82c109c4dced733ff4f64957a398aa2 verified. N192, scene 6, ν=.004, seed=0, fresh start, dt_divisor=2, 1406 steps ending t=4.142569711678084, 1407 history rows all quality mask zero. Four full velocity+pressure fields (steps 1,694,1265,1406), no raw t=0 field. Same analytic u0=(sin y+.12 cos z,.12 sin z,cos x+.12 cos y): first-step independent native FP64 RK4 differs from actual saved field_1 at t=.00298000507 by relative L² 3.94e−8. No claim independent full trajectory.

## 1. SCORE THE ORIGINAL BLIND LOCK FIRST
Assumed leading error ∝N^(−2); factor r=(160^(-2)−192^(-2))/(128^(-2)−160^(-2))=44/81=.54320987654321.
| locked observable | prediction | actual | difference |
|---|---:|---:|---:|
| relative H² gap 160→192 near second doubling | .005702339569 (0.57023%) | .005637006029 (0.56370%) | −.000065333540 (1.146% below prediction) |
| Z(4), archive half-norm | 2.219262778541 | 2.219271448362 | +8.66982e−6 |
| first negative Y' crossing | 3.924318978858 | 3.924577038369 | +.000258059512 |
The raw H² prediction used the preceding observed nearby second-record gap .01049748875; actual evaluation uses exact N192 event time 3.748297314839199 and small native Taylor alignment of N160 from its archived 3.750975548628293. Z(4) interpolated between native times 3.9980255310121247 and 4.000814821717581, crossing interpolated in actual log. The published rounded predictions 0.57%,2.21926,3.9243 were not adjusted. No preannounced tolerance to invoke as formal PASS; all three predictions close. Strict 1e−6 H² test plainly not met, no lowering the standard.

## 2. Does the vector error point in the predicted direction?
At the exact N192 saved second-record time t=3.748297314839199, shift N128 and N160 archived fields with the actual discrete MAC time derivatives, third-order Taylor (v=F(u), j=DN(u)[v]−νLv, k3=DN(u)[j]+2N(v,v)−νLj). Respective shifts −.0041821948033 and −.0026782337891, cubic-minus-quadratic relative H² corrections 4.32e−7 and 1.14e−7. Small correction diagnostics, not rigorous time remainder. Phase-align staggered velocities, no arbitrary spatial translation, remove ambiguous Nyquist planes explicitly, zero-pad to N192. Omitted H² norms .00016349,.00011346,.00013240 for N128,N160,N192. Full gap includes unmatched non-Nyquist tails. 
Set d1=u128−u160, d2=u160−u192 in same Fourier H² inner product. On common trusted modes max_i |k_i|<64, compute α=Re<d2,d1>/||d1||², cos=Re<d2,d1>/(||d2||||d1||), and residual ||d2−r d1||/||d2||, locked r=44/81.
| region | fitted α | cosine | relative residual | norm ratio |
|---|---:|---:|---:|---:|
| common, all | .536716 | .996094 | .089117 | .538821 |
| 0–2 | .543581 | .99999977 | .000966 | .543581 |
| 2–4 | .544127 | .99999682 | .003033 | .544129 |
| 4–8 | .544516 | .99995994 | .009267 | .544538 |
| 8–16 | .543476 | .99947088 | .032530 | .543764 |
| 16–32 | .534933 | .99507847 | .100279 | .537579 |
| 32–64 | .479114 | .97158144 | .270044 | .493128 |
Above radial 64, direction fails (full band cos −.41577); this tiny high tail is retained. Noncommon support contributes .03737% of squared full d2 at this record. Full (including unmatched tails) norm ratio .5389113355 implies apparent unequal-spacing p≈2.03866, compatible with the original second-order forecast. This joint vector check is more discriminating than a lucky norm; it supports a leading spatial error pattern on resolved modes, not a rigorous PDE error bound.

Bandwise relative H² 160→192 errors around second record: 0–2 .02788%, 2–4 .04259%, 4–8 .21345%, 8–16 **1.06334%**, 16–32 **3.63307%**, 32–64 15.65319%, ≥64 125.47% (tiny amplitude/noise). Squared full d2 shares respectively .01029%, .23035%, 6.10769%, 41.49429%, 48.71793%, 3.39689%, .04256%. Thus high sectors remain the big difference even while their direction converges. Around first record t=2.07410872992202 (same-time alignment) full relative H² gap .0003556922; common cos .85120, common relative vector residual .53717, 42.50% squared discrepancy on noncommon spatial support. Early high modes are very small and FP32-related high-frequency differences materially affect H². On first record low bands 0–8 and band 8–16 leading vector factors still ≈.5434–.5447 and cos≥.99975. Do not remove the noisy tails to manufacture a PASS.

## 3. Early slowing signal: β=2, not β=0
Archive half-norm Z, Y=Z', H=Y/(2Z²). For Y>0 define β=ZY'/Y². Exact H'=(Y²/(2Z³))(β−2). H peaks when β crosses 2 downward; raw acceleration Y' crosses zero when β crosses 0. Compute the first root of ZY'−2Y² during Y>0 by linear interpolation at actual sample times:
| N | β=2 downward | β=0 downward | lead |
|---:|---:|---:|---:|
|128|1.155798995186|3.924345561778|2.768546566593|
|160|1.155756109327|3.924328336046|2.768572226719|
|192|1.155732212927|3.924577038369|2.768844825443|
At the latter N192 Y=.697803563>0: enstrophy is still increasing. This stable early signal is an empirical normalized-growth slowdown on this same physical configuration, NOT a proved universal prediction of a later Y' sign, nor an enstrophy maximum. It makes the two distinct dynamical events explicit, independently of the tiny integrated pressure cancellation sign.

## 4. Signed pressure and full coupled time evolution
At matched t=4 independent partial trapezoidal integration of every term in H0+∫Y'/(2Z²):
| pressure subtotal | N64 | N96 | N128 | N160 | N192 |
|---|---:|---:|---:|---:|---:|
| ∫(iso+aniso)/(2Z²) | −.000533796652 | −.000147516798 | −.000005617912 | +.000061327323 | +.000098037923 |
| adjacent simple N^-2 extrapolation (not certified) | — | +.000161507 | +.000176824 | +.000180341 | +.000181471 |
N192 individual contributions stretch +.772805325163, pressure iso −.072137224054, pressure aniso +.072235261977, viscω −.038117002971, viscS −.000019601979, −D' −.064396898183, R_center −.000780657082, R_mac +.000471450352. Complete total .662229799472, interpolated B_G .662229784975 (difference 1.45e−8). Pressure cancellation 99.93209%, not exact and not monotonically increasing with resolution. The small positive integral stabilizes toward an illustrative +.00018147 extrapolation, while total negative curvature arrives at essentially the same time. Actual instantaneous pressure contribution at t=4 +.01498152123, not negligible compared to Y'=-.01372277535; retain it with all other channels. No universal negative pressure assumption. At t=4, energy .475060329715, Z 2.219271448362, Y=.697289941413, H=.070788509601, P=.958198329093, D=.260908387680. First/second doubling times 2.072666892465,3.747166660678. End h/η=.7593, P_mac−P_geom=.000892474. No observed Z turnover.

## 5. All four N192 raw fields independently recomputed
Same conservative native MAC FP64 evaluator from 5272077, no smoothing/initial projection, exact quadratic polarizations. Individual raw hashes:
- field_1.f32: 6a551a7d6fc39a5a814ae1e61aaae826121dfbd4098669a279bd18c72d76ab6d
- field_694.f32: 125abf44a591aac0d43b0c16c2dd520b8d59ab1aca1c1b99c55e8d3eb6d6ff
- field_1265.f32: c466fd1e9c7d085aa91dc1e5fed1b82f97a26c682eda0ca843e88359d7a12b7b
- state.f32: 634788f66a93c04a719cd4f33a41c880de87f9e53866437719dc1f10887d4a26
Max absolute Y deviation 2.33e−8; Y' discrepancy 8.04e−8; relative saved pressure discrepancy ≤2.89e−7.
Fixed native |k|≥16 receiver:
| step | t | high self−D_H | high total−D_H |
|---:|---:|---:|---:|
|1|.00298000|−1.67590e−10|−1.67447e−10|
|694|2.074109|−1.15517e−7|+5.93653e−7|
|1265|3.748297|−.002703966213|+.002731023301|
|1406|4.142570|−.007463858744|+.006633956373|
At second record LL→H=.004927708039, mixed→H=.000507281475. Terminal LL→H=.012762469578, mixed→H=.001335345539; native terminal Y=.693388153946>0, Y'=-.041403078643. Thus high receiver regeneration by lower/mixed interactions despite high self damping is replicated across all five meshes 64,96,128,160,192 and 96 half-step. No proof of infinite regeneration or universal upper bound. N192 exact endpoint 4.14257 differs substantially from N160 4.03807; no fabricated endpoint H² comparison.

## 6. Final scope
The original point forecast succeeded quantitatively on all three observables, with leading direction verified strongly at the second record on actual common resolved fields. This is a useful prospective numerical success for the single smooth finite periodic scenario. H² relative discrepancy remains .005637 (strict 1e−6 FAIL), FP32 tails remain explicit, and no certified continuous trajectory or general R³ theorem follows. The global signed residuals and upper-bound program remain open. No 3/4 D3 debit.
