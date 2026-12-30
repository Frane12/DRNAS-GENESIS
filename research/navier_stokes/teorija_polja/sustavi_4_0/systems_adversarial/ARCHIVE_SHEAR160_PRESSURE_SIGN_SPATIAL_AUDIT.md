# DRNAS — shear 160³: pressure sign change versus stable total braking
30 December 2026. **Finite periodic numerical mechanism replicated; strict full H² spatial control still FAIL; GLOBAL REGULARITY OPEN.** Follow-up to d26172a2 and 033e8f10. No new reserve, no use of protected 3/4 D3.

Archive https://github.com/Frane12/DRNAS-GENESIS/releases/download/zadotsona/DRNAS-1798656788220-160x3-1798656942606.zip; downloaded SHA256 e4339f12a7e7bd412ac819076ea531c2b6e5f255c7a6054a7b1568d9145b2304 verified. N160 scene=6, ν=.004, seed=0, fresh start, actual dt_divisor=2, 1093 steps ending t=4.038065637177788, 1094 history rows all quality mask zero. Four full velocity+pressure fields (steps 1,554,1011,1093), no raw t=0 field. Same analytic u0=(sin y+.12 cos z,.12 sin z,cos x+.12 cos y) first-step independent native FP64 RK4 differs from actual saved field_1 at t=.0037330873254014 by relative L² 3.961e−8. No claim independent full trajectory.

## 1. Matched scalar time ladder
Use half-norm Z in history. New data interpolated at t=4 (bracket t=3.99978893113 and 4.00327181442), not compare different endpoint times.
| diagnostic | 64³ | 96³ | 128³ | 160³ |
|---|---:|---:|---:|---:|
| Z(4) | 2.203325152 | 2.213074891 | 2.216655497 | 2.218345016 |
| E(4) | .475217794 | .475120068 | .475085352 | .475069161 |
| first doubling t | 2.078032181 | 2.074676241 | 2.073506992 | 2.072962671 |
| second doubling t | 3.765479293 | 3.754145166 | 3.750091740 | 3.748199100 |
| Y' crosses negative | 3.950673777 | 3.926523690 | 3.924345562 | 3.924328336 |
| Y(4) | .690316030 | .694086854 | .695866008 | .696774136 |
| Y'(4) | −.008095737 | −.013060534 | −.013657232 | −.013733747 |
| H(4) | .071098556 | .070858442 | .070810828 | .070795220 |
| max vorticity(4) | 4.90736755 | 4.76668909 | 4.71439182 | 4.69106586 |
| B_G(4) | .659342526 | .661069075 | .661734478 | .662053557 |
Difference Z(4) 128→160 .07616%; curvature-reversal time shift only 1.72257e−5. Full N96 half-step scalar comparisons in 033e8f10 already show timing robustness at fixed N. No independent N128 or N160 dt/4 supplied. This is negative acceleration of Z, NOT a peak of Z; Y is still positive. N160 endpoint h/η=.9038, P_mac−P_geom=.00119705.

## 2. Pressure subtotal actually crosses zero; keep full signed work
Independent trapezoid integration on actual time grid, truncated at t=4. All terms are in H0+∫Y'/(2Z²), not independent energy budgets.
| channel | N128 | N160 |
|---|---:|---:|
| stretch | .772444018323 | .772677982623 |
| pressure iso | −.071819592021 | −.072025037883 |
| pressure aniso | .071813974109 | .072086365205 |
| visc omega | −.037924076939 | −.038048842399 |
| visc strain | −.000042423110 | −.000027841228 |
| −D' | −.064233456251 | −.064338203551 |
| R_center | −.001755372564 | −.001123866272 |
| R_mac | .001082289689 | .000683860209 |
| pressure subtotal | −.000005617912 | +.000061327323 |
N160 independent total .662053562988 differs from interpolated B_G by 6.20e−9. Cancellation percentages 99.61816 (64), 99.89656 (96), 99.99609 (128), 99.95744 (160) — DO NOT infer exact cancellation by increasing resolution. The integrated physical pressure subtotal reverses sign as predicted as a possible numerical sign uncertainty in d26172a2. Simple noncertifying N^(−2) Richardson extrapolates from adjacent pairs: +.000161507, +.000176824, +.000180341. These estimates are consistent with a small positive continuum integrated pressure for this field, not a proof or rigorous sign. Meanwhile onset of negative curvature nearly unchanged on final two meshes. This demonstrates that tiny accumulated pressure subtotal alone is not the turn mechanism. The instantaneous pressure contribution at t=4 remains positive (.01405903→.01465225), is not negligible relative to the small negative total Y', and must stay in the full coupled ledger. No universal negative pressure assumption.

## 3. All four N160 fields evaluated independently
Same conservative native MAC FP64 evaluator from 5272077, exact quadratic polarizations for v and j, no smoothing/initial projection. Archive-level hash confirmed; raw individual hashes calculated:
- field_1.f32: 246d9297841965d3cb3d16a8b5a2b87e1b12e0265a370cff534ce2ee0003fa95
- field_554.f32: 0a607476492a4a918d595b61f0cf9d5e6a63950d9c88a7bf3316bbdb067c42b0
- field_1011.f32: 84a8be669412c0a8420aa9177afd757ed7c6694791e297da58991c13c4f6e019
- state.f32: 9d094403aced9d8708a335169ab3ae6f31b3500353cb0fd5f2b7f0a432726bc5
Max absolute Y deviation 4.69e−8, Y' discrepancy 5.19e−8, saved pressure relative discrepancy ≤2.64e−7. Terminal native Y=.696116020395, Y'=−.020876990597.
Fixed |k|≥16, physical native MAC receiver:
| step | t | high self−D_H | high total−D_H |
|---:|---:|---:|---:|
|1|.00373309|−8.522e−11|−8.541e−11|
|554|2.074124|−1.12137e−7|+5.83708e−7|
|1011|3.750976|−.00272993473|+.00278487482|
|1093|4.038066|−.00579467666|+.00535706681|
Terminal LL→H=.010092341944, mixed→H=.001059401525. Sampled second record total high net on 128³ +.002870338184, 160³ +.002784874817, ≈3% relative discrepancy at nearby record times. Repeated high recipient gain with negative high self net is observed on all four meshes plus N96 half-step, not a proof of infinite history.

## 4. Matched physical-time spatial diagnostics
N128 and N160 saved neighboring fields do not have exactly equal times. Shift N128 native velocity from its saved time to exact corresponding N160 time using third-order Taylor expansion of the FULL discrete MAC operator, no artificial phase shift. v=F(u), j=DN(u)[v]−νLv, k3=DN(u)[j]+2N(v,v)−νLj. The backward time shifts are tiny but not independently certified; report cubic-vs-quadratic discrepancy, not an actual rigorous remainder. Fourier align staggered faces, exclude ambiguous Nyquist only, zero-pad to 160, use full inhomogeneous H^s norm relative to N160.
| exact N160 time | N128 shift | H0 | H1 | H2 | cubic−quadratic H2 |
|---:|---:|---:|---:|---:|---:|
|2.074123999|−.001289300|.000162027|.000229762|.000496345|1.13e−9|
|3.750975549|−.001503961|.000876440|.002790087|.010497489|2.01e−8|
|4.038065637|−.006324965|.001221265|.004087353|.015337067|2.29e−6|
Earlier second-neighbor H2 differences 64→96 .070343, 96→128 .023145, now 128→160 .010497. These are at slightly different near-record actual times and with different interpolation; trend is favorable, not a certified convergence rate. At second record 128→160:
| band | squared H² difference share | relative band H² error |
|---|---:|---:|
|0–2|.01003%|.0005134|
|2–4|.22496%|.0007847|
|4–8|5.96223%|.0039263|
|8–16|40.71331%|.0195651|
|16–32|49.00386%|.0669364|
|32–64|4.07800%|.2923471|
|≥64|.00760%|1.3134075|
93.80% of squared H² spatial difference still at frequencies ≥8. Relative band discrepancies improved strongly: 8–16 from 4.21% to 1.96%, 16–32 from 14.46% to 6.69%, higher bands remain challenging. Omitted Nyquist H2 norms at second record .0001633 and .0001070, at terminal .0005333 and .0001088. No full t=4 exact snapshot for either N128/N160. Strict 1e−6 spatial gate FAIL; do not lower or remove gate, and no global regularity claim. ¾D3 untouched.
