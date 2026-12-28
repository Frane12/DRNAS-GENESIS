# Logarithmic Rsharp audit of the accepted first record
Same unforced periodic/Galerkin NS path and full common-object ledger, no Tao dynamics, no new evolution, no 3/4 D3 debit. Source archived 45 full Fourier samples in commit 33dc5e42ee70f48d46413bdba5402b7f8114aa7f. Exact replay of the original accepted histories at branch commit 3ceacbb91f06af5ed9e2314e6ce0cf6cb3c43898, [workflow 52338486665](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/52338486665), dense matcher job 161891756792.

Definition: X=M/Z0, w=1/(1+logX), h=2X^(1/4), L=log(1+logX). Rsharp=integral w P_full dt - B_mem. This is full physical pressure minus actual Stieltjes memory, NOT the earlier HH-only diagnostic and NOT the final multisection R_N. Native corrections: GalCorr, full_qN_pressure_def, nu_q_D_def. The signed endpoint estimator is Δ(wS_h)+∫wD_h − ∫w(GalCorr+adv_def+visc_def), with each term retained once. No new D3 expense.

The accepted first record is t=0.06079715862989426, X=2.0000000002771166, L=.5265890342208792. Source raw archive pinned SHA256 primary 0607aac186e4c5ca20ace438048ebd4ce31320508b5e7c18b55f995fe3578c06, half 880b7dd0be2a23fc135222a8d24ea85ebbe991f794ea0cc956d83fc7085fa31d, spatial 74260996bd7ef00491fcb5689001322aee621be390e6e3af6a55bb944eadec05. Accepted terminal hashes primary 41e3d1897b08c4e1ef0f8736c7dede19d0412d2fb554c42063a940369245d4ba, half 03048de87f97b35cfe3969cbea5fede6c816c10cef8721879e36abe2587007a2, spatial cd1c250f8677812227efec2043894126590644514414a73a0ba085dd8e8ead61.

## Dense PASS supersedes sparse temporal estimate
438 full samples per lane, all original native trajectory bit hashes verified. Fine Simpson for time and actual log M, separate coarse and trapezoid check, conditional record-rate memory, independent pressure IBP, and across-lane control.

| Quantity | N320 primary | dt/2 N320 | N352 |
|---|---:|---:|---:|
| Rsharp | -81.57519644879945 | -81.57519644881445 | -81.5751964357437 |
| Rsharp/L | -154.9124481285391 | -154.91244812854114 | -154.91244810374604 |
| Endpoint-ledger Rsharp/L | -154.91244812891216 | -154.91244812890798 | -154.91244810411942 |
| Native-accounted absolute closure | 1.964533866e-10 | 1.931813815e-10 | 1.966018323e-10 |
| Weighted D_h/L | 1.286349492e-5 | 1.286349492e-5 | 1.286349472e-5 |

Primary ∫wP=19.279754809665356, B_mem=100.8549512584648, rate B=100.85495125827768, weighted D_h=6.773775364780478e-6. All dense gates true, nested maximum 2.163373e-10, temporal cross-lane 1.839611e-13, spatial cross-lane 1.600455e-10, versus frozen 5e-7 comparative threshold. Native-accounted normalized closure about 3.73e-10. This is a stringent finite numerical quadrature control, not an interval proof of a continuum time integral, not a proof for arbitrary R3.

Earlier 15-sample-per-lane trapezoids are retained, not erased: primary direct ratio -155.249567003896, conditional-rate ratio -154.547213451057, all-corrected endpoint ratio -154.912448126784, absolute closure -0.177523103916; rate-vs-Stieltjes normalized gap .70235355. Dense control resolves this sparse quadrature discrepancy. All 45 sparse cumulative prefixes in logarithmic_Rsharp_first_record_prefixes.json; ratio at t=0 undefined and recorded null. Sampled first-record ratios become less negative across the stage (-175.25976569 at .005 to -155.249567 at terminal); no extrapolation.

## Excluded second-stage pilot
All three pilot lanes reached .065, but original strict spatial H2=1.8690446039075068e-6 exceeds 1e-6. Temporal H2=6.823247666894562e-13 passed. Matcher job 161878292814 reports next_segment_allowed=false. Actual record near 2926.21184693315 below second-record threshold 5393.000256. Thus no second complete record, and pilot is rejected for later-path use; its two pressure endpoints are insufficient for a signed integrated result and are not included. No further continuation launched.

Conclusion: negative signed full-pressure-memory action established as a numerically controlled first-record finite-prefix observation. It is not a uniform logarithmic upper bound, o(log(1+log X)), or evidence sufficient to declare global regularity. Global regularity remains OPEN.
