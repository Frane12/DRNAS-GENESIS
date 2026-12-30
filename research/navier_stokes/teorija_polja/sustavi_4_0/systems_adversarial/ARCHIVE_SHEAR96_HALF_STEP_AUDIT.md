# DRNAS — genuine 96³ dt/2 time-refinement audit
30 December 2026. **Same-mesh scalar time control strongly agrees; strict full-field H² threshold remains unmet. GLOBAL REGULARITY OPEN.** Follow-up to aec943aa and 4ad680e3. No new reserve, no use of protected 3/4 D3.

Archive https://github.com/Frane12/DRNAS-GENESIS/releases/download/zadotsona/DRNAS-1798654930774-96x3-1798655024810.zip; downloaded SHA256 6b84d997153a21d7a7c45c8a7fcbde2f65b82ddbe4e68aa11e02e90d972c6cd8. Compare original N96 SHA256 016041913ac6183536484d943d64e68501174004ad27b2c6fc72817dd4d15385; its bit-identical replay is not a third temporal control. Same t=0 initial file byte-for-byte, same ν=.004, scene=6, seed=0, fresh start. Real dt_divisor=2, base median step .01353693534, fine .00675925757 (ratio .49932); base max .01405366414, fine .00702686329. Fine endpoint manual stop t=4.274845040688491, 637 steps, 638 history rows; base 297 steps, 298 rows, endpoint t=4. All 638 fine quality masks zero. All 14 declared initial/record-field hashes across the two archives verified, eight fields per archive including terminal.

## 1. Matched scalar time audit
Fine t=4 values interpolated between actual samples t=3.999212509727383 and 4.005525421394411; DO NOT compare t=4 with t=4.274845. Time intersection only.
| diagnostic | N96 base | N96 half |
|---|---:|---:|
| first Z doubling, crossing | 2.074676241406 | 2.074683554705 |
| second Z doubling | 3.754145165765 | 3.754145671077 |
| Y' switches negative | 3.926523689705 | 3.926529443970 |
| pressure signed curvature becomes positive | 1.254163967945 | 1.254162350983 |
| E(4) | .475120067734 | .475120117526 |
| Z(4), half norm | 2.213074891104 | 2.213074939160 |
| Y(4) | .694086853553 | .694086628377 |
| Y'(4) | −.013060534078 | −.013060789822 |
| H(4) | .070858442374 | .070858510853 |
| J_plus(4) | .590209126214 | .590209709239 |
| pressure_signed(4) | .012831457936 | .012831511756 |
| B_G(4), independent partial trapezoid | .661069075110 | .661069131126 |

First/second record time differences 7.31e−6 and 5.05e−7. First curvature reversal agrees within 5.75e−6 in interpolated time. At t=4 Z discrepancy 4.81e−8 absolute, relative ≈2.17e−8; E discrepancy 4.98e−8. Not an enstrophy turnover: both Y>0. At fine actual extended endpoint t=4.274845, Z=2.402697243, Y=.683309847, Y'=−.066601666, pressure_signed +.01693145, H=.059181993; the fluid is still increasing Z with declining growth rate. No future sign prediction.

Independent signed integral truncating each native history at t=4:
| channel | N96 base | N96 half |
|---|---:|---:|
| stretch | .771940388728 | .771940593651 |
| iso pressure | −.071380620147 | −.071380602255 |
| aniso pressure | +.071233103349 | +.071233065607 |
| visc omega | −.037657236408 | −.037657274489 |
| visc strain | −.000071513896 | −.000071512701 |
| −D' | −.064020845411 | −.064020936072 |
| R_center | −.003118999214 | −.003118993115 |
| R_mac | +.001975651781 | +.001975644174 |
| pressure subtotal | −.000147516798 | −.000147536649 |

Cancellation 99.89656% vs 99.89655%, defined 1−|sum|/(sum of absolute integrated pressure components), NOT pointwise cancellation. Signed curvature ledger agrees very strongly on the fixed spatial grid; neither pressure components nor residual are enough individually.

## 2. Native raw fields and high receiver
Same independent FP64 MAC evaluation as 5272077: exact positive-to-negative face convention, full discrete pressure, N derivative via quadratic polarization, no smoothing or projection of input. All eight fine fields evaluated. Maximum Y' discrepancy to archive 7.65e−8, maximum Y discrepancy 2.63e−8; saved pressure relative max 2.83e−7. At t=4.274845 native Y=.683309871703, Y'=−.066601589332. Same |k|≥16 fixed band, signed:
| half step | high self−D_H | high total−D_H |
|---:|---:|---:|
|303|−9.38000e−8|+5.18052e−7|
|304|−1.02142e−7|+5.59911e−7|
|305|−1.11158e−7|+6.04781e−7|
|554|−.00279798307|+.00305975834|
|555|−.00284937008|+.00310631789|
|556|−.00290153291|+.00315351282|
|637|−.01071437460|+.00926213634|
At fine endpoint LL→H=.01776070508, mixed→H=.00221580587. The high receiver signs agree throughout the two record-neighbor triplets; even as global enstrophy curvature is negative, high-band regeneration persists via interband donors. This is the numerical mechanism, not universal upper control.

## 3. Full field temporal gate, DO NOT PROMOTE
There is no full fine t=4 field. Compare exact coarse record fields/two common bracket times to cubic Hermite velocity interpolation of the actual native fine record fields, using independent native full derivatives at each bracket endpoint. Same grid and native components, so phase cancels. Inhomogeneous Fourier H² sum (1+|k|²)^2 applied to all resolved modes. All Nyquist contributions retained here since same grid/face convention. No arbitrary alignment or filtering.
| common t | relative H0 | relative H1 | relative H2 |
|---:|---:|---:|---:|
|2.079484103138 (coarse exact)|4.72795e−7|3.72607e−6|8.60382e−5|
|3.751488686086 (coarse exact)|9.82247e−7|4.00823e−6|4.23034e−5|
|3.7541454 (both bracketed)|9.82952e−7|3.98062e−6|4.15811e−5|

For the first two comparisons, relative fine Hermite-vs-linear H² differences 3.93e−7 and 3.00e−6. At last common t both interpolated, corresponding coarse/fine differences 6.33e−5 and 2.37e−5; this is weaker time reconstruction. These are diagnostics, not rigorous interpolation bounds. Relative H² differences remain above strict 1e−6 gate; cannot certify temporal H² convergence, despite excellent scalar consistency and very small native derivative mismatch. Original spatial 64→96 discrepancy in full H² at t=4 is 9.92%, much larger. Need separate N128 control and matched full t=4 output with explicit precision/temporal gate. Do not equate 638 zero machine masks with proof. Relevant projected velocity, pressure and energy are evaluated on original native data, not a continuum solution. ¾D3 untouched.
