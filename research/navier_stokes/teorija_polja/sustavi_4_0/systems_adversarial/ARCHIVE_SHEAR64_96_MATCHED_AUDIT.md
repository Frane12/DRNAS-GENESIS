# DRNAS — matched physical shear 64³/96³ audit
30 December 2026. **Independent native algebra PASS; strict cross-grid field convergence FAIL; GLOBAL REGULARITY OPEN.** Follow-up to 5272077. No new reserve, no use of protected 3/4 D3.

Archive 96³: https://github.com/Frane12/DRNAS-GENESIS/releases/download/zadotsona/DRNAS-1798654265967-96x3-1798654315241.zip
SHA256 016041913ac6183536484d943d64e68501174004ad27b2c6fc72817dd4d15385 (actual download verified). Earlier 64³ archive SHA256 ac2dc60510f8eca34eb1a2806e9d4040d508f79759e14af1354add263b28d273. Both scene=6, ν=.004, seed=0, perturbation=0, fresh start, actual endpoint t=4, periodic MAC positive faces, Vulkan FP32. 96³ has 297 steps, 298 rows, seven checked record fields plus terminal full field. All seven supplied hashes match; six fields include pressure. 64³ 189 steps, 190 rows. Do not equate spatial refinement with an independent dt/2 test: adaptive CFL steps differ simultaneously (median .0213181→.0135369).

## 1. Same initial condition, matched scalar evolution
The common continuum initial field from low Fourier modes of BOTH raw inputs is
u0=(sin y+.12 cos z, .12 sin z, cos x+.12 cos y).
Positive MAC face alignment on cell centers at (i+1/2)h uses U_j←U_j exp(−iπ(Σk+k_j)/N). Main coefficients match to a few e−8; separate pressure fields are discrete solves, not identical arrays.

| diagnostic (Z=half norm) | 64³ | 96³ |
|---|---:|---:|
| Z0 | .510389824 | .510617673 |
| Z(4) | 2.203325152 | 2.213074891 |
| Z(4)/Z0 | 4.316946 | 4.334113 |
| E(4) | .475217794 | .475120068 |
| first doubling t (interpolated) | 2.078032181 | 2.074676241 |
| second doubling t | 3.765479293 | 3.754145166 |
| H peak t | 1.151268256 | 1.150499157 |
| H(4) | .0710985556 | .0708584424 |
| total pressure curvature sign flips + at t | 1.281847187 | 1.254163968 |
| Y' crosses to negative at t | 3.950673777 | 3.926523690 |
| Y(4)>0 | .690316030 | .694086854 |
| Y'(4)<0 | −.008095737 | −.013060534 |
| max vorticity at t=4 | 4.90736755 | 4.76668909 |
| J=∫Y²/Z³ (independent trapezoid) | .5882424174 | .5902100166 |
| B_G | .6593425262 | .6610690751 |
| B_G−B_via_H | 1.55317e−6 | 6.16164e−7 |
| E budget defect independent | −1.10878e−7 | 1.57077e−9 |
| Z budget defect independent | 7.13233e−6 | 3.19522e−6 |
| quality marks zero | 119/190 | 298/298 |
| terminal h/η | 2.2490 | 1.5010 |
| terminal P_mac−P_geom | .0108056 | .00378179 |

Z(4) differs by .44%, E by .021%, but Y' still differs substantially in relative terms because of cancellation. Both full trajectories agree qualitatively: H falls long before Y' changes sign; viscosity brings Y' below zero while Y>0. There is NO observed turnover of Z itself. The apparent global dynamics looks similar; no exact first crossing or future prediction is established.

## 2. Entire signed normalized curvature ledger, independent integration
H0 + ∫Y'/(2Z²) using actual times and all contributions, no duplicate record.csv.
| Channel | 64³ | 96³ |
|---|---:|---:|
| H0 | −.007830853144 | −.007830853672 |
| stretch | +.770520096405 | +.771940388728 |
| isotropic pressure | −.070165567434 | −.071380620147 |
| anisotropic pressure | +.069631770783 | +.071233103349 |
| visc omega | −.036913241140 | −.037657236408 |
| visc strain | −.000139884858 | −.000071513896 |
| −D' | −.063493340143 | −.064020845411 |
| R_center | −.007010912352 | −.003118999214 |
| R_mac | +.004744458037 | +.001975651781 |
| total | .659342526154 | .661069075110 |
Pressure subtotal −.000533796652→−.000147516798; absolute-sum cancellation 99.618%→99.897%. Both signs and residuals retained. Net pressure tiny in this particular integrated functional, not a proof of universal pressure cancellation. At t=4 actual N96 stretch +.371676477, pressure +.012831458, viscω −.151080734, viscS −.000856842, −D' −.242299761, combined R −.003331132. Joint sum −.013060534. The fine grid thus confirms the qualitative physical curvature brake, not a turning point of enstrophy.

## 3. Eight raw N96 fields independently checked
Use same pinned conservative native MAC FP64 evaluator from 5272077, no smoothing/initial projection. Recalculate discrete Poisson pressure and v, j by exact quadratic polarization. Max absolute discrepancies to archive: E 1.61e−9, Z 4.38e−8, P 2.31e−8, D 3.89e−9, Y' 7.20e−8. Max divergence 5.01e−6 (FP32 inputs); max absolute nonlinear kinetic work 4.29e−11. Saved pressure max relative discrepancy 2.60e−7. Terminal independently Y=.694086866205, Y'=−.013060463053.
| N96 step | time | high self−D_H | all high−D_H |
|---:|---:|---:|---:|
|0|0|−2.084e−12|−2.084e−12|
|151|2.06552|−8.59606e−8|+4.78546e−7|
|152|2.07948|−1.02002e−7|+5.59368e−7|
|153|2.09344|−1.20738e−7|+6.52230e−7|
|277|3.75149|−.00279958693|+.00306122620|
|278|3.76429|−.00290319650|+.00315503327|
|279|3.77708|−.00300993733|+.00325138930|
|297|4|−.00548080568|+.00538500465|

Same fixed |k|≥16 receiver as N64. Terminal LL input +.009750577108, mixed +.001115233219, self +.000001657451, D_H=.005482463128. Thus negative self net and positive total net robust across both grids' sampled record triplets; absolute terminal high total changes from .00697503 to .00538500 (23%). Not enough to bound future regenerations. No mislabeling LL positive as energy creation: this is enstrophy production of a receiver.

## 4. Strict spatial gate still FAIL despite clean N96 diagnostic mask
Use actual identical t=0 and t=4 saved fields, full Fourier positive-face phase alignment (no arbitrary translation or time shift). Zero-pad 64 Fourier modes into common 96 grid; remove each native ambiguous Nyquist plane, measure its omitted H² norm separately. Compare against finer norm using inhomogeneous H^s norm, sum (1+|k|²)^s |U|², no incompressibility projection to improve agreement.
| t | relative H0 | relative H1 | relative H2 |
|---:|---:|---:|---:|
|0|3.5291e−8|7.7368e−7|2.1604e−5|
|2.08 (linear time interpolation of two bracketing record fields each)|.00100097|.00141178|.00282144|
|3.765 (same bracket interpolation)|.00543150|.01764884|.07034347|
|4 (exact simultaneous snapshots)|.00714352|.02448126|.09921432|
Terminal absolute H2 difference .86468295; omitted Nyquist H2 norms .15540658 (64) and .01061555 (96). Pressure L2 relative .01046893 at T=4. Intermediate rows are interpolated diagnostics, not exact-time certified fields. Native H² convergence is not established by machine-mask cleanliness. Even a strict 1e−6 relative spatial gate plainly fails. At t=4 the squared H² difference is attributable to:
| |k| band | share of squared difference | relative band H² error |
|---|---:|---:|
| |k|<2 | .00405% | .00343 |
| 2≤|k|<4 | .12519% | .00614 |
| 4≤|k|<8 | 3.52293% | .02722 |
| 8≤|k|<16 | 30.20002% | .14102 |
| 16≤|k|<32 | 55.56510% | .49941 |
| |k|≥32 | 10.58271% | 1.63213 |

About 96.35% of the squared H² difference lies at |k|≥8. This is precisely where a supposed universal high-band upper bound must be carefully resolved. Keep these FAILs; no change of gate. Need N128 and separate dt/2 on same field, matched snapshots at t=2.08,3.765,3.9265,4. The positive high recipient sign is a robust finite-data observation, not a precise magnitude or spatial theorem.

## 5. Next diagnostic
For the complete material-adjoint pressure work, the independently tested six-scalar forward tracer approach on main c011bbc6 allows multiple terminal detectors without every 3D stage in exported files. The genuinely center-restricted annular covariance still needs targeted backward replay. Neither original archive contains these true adjoint-dependent measurements, so do not claim new annular PASS. Record actual projection, pressure, physical and discrete momentum/energy residuals, and native stage timing. No global proof and no 3/4 D3 charge.
