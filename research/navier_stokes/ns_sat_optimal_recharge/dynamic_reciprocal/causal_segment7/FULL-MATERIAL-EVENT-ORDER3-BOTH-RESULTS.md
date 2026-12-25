# Full native third-order pressure event audit, both fields

[Run 51842708480](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51842708480): both jobs completed success, all requested third-order pressure and material jets, no fallback. t=.5615 actual K41 with M180/250/360/432; t=.600 actual K63 M256/384/512/640. Both final grids >10K include complete fifth-order pressure support from u_ttt and all binomial cross products. Independent full standard and centered anchor reconstructions. Existing N24 dense-v-streamed maximum relative-scaled error 1.61e−9; anchored reference max1.63e−12. Floating point signed diagnostics, not continuum enclosure.

| t | f | f′ | f″ | f‴ | anchored f‴ | anchored−standard |
|--|--:|--:|--:|--:|--:|--:|
| 0.56150 | 3.081297230005 | -115.2090155868 | 17.24201615527 | 2792.701134610 | 2792.701166477 | 3.186748e-5 |
| 0.60000 | -1.317593058288 | -112.7516267387 | 103.7576513750 | 1759.241950090 | 1759.242058798 | 1.087087e-4 |

## External conditional jet ranges, numerical endpoints only

Check longitudinal x component of total material acceleration second derivative a2 and pressure acceleration third derivative A3=AP3. These are sample membership checks of the requested external intervals, **not** a proof of interval validity or between-sample extrema.

| t | coefficient | lower | observed | upper | margin to nearer endpoint | status |
|--|--|--:|--:|--:|--:|--|
| 0.56150 | a2_U | -19.65 | -16.094224310720 | 0.31 | 3.5557757 | PASS |
| 0.56150 | a2_V | -9.95 | -8.5876390627333 | 0.31 | 1.3623609 | PASS |
| 0.56150 | A3_U | -0.31 | 87.640769706964 | 128.11 | 40.469230 | PASS |
| 0.56150 | A3_V | -0.31 | 81.190088179770 | 98.87 | 17.679912 | PASS |
| 0.60000 | a2_U | -19.65 | -12.451956377566 | 0.31 | 7.1980436 | PASS |
| 0.60000 | a2_V | -9.95 | -5.7804148348554 | 0.31 | 4.1695852 | PASS |
| 0.60000 | A3_U | -0.31 | 100.10541761554 | 128.11 | 28.004582 | PASS |
| 0.60000 | A3_V | -0.31 | 66.409563588766 | 98.87 | 32.460436 | PASS |

## Full signed third derivative terms t=0.56150

| derivative orders (first factor, geometric L, third factor) | first triple | second triple |
|--|--:|--:|
| 0_0_3 | 5.5328573608e+1 | -8.6342997875e+1 |
| 0_1_2 | 1.9970438509e-26 | 7.2107513799e-24 |
| 0_2_1 | -2.8589776660e-15 | -3.5814536017e-14 |
| 0_3_0 | 1.0661435192e-14 | -6.8721005238e-15 |
| 1_0_2 | 5.1962516551e+2 | 1.6556376108e+2 |
| 1_1_1 | -8.8008722759e-27 | 3.7052149345e-26 |
| 1_2_0 | -6.4759370548e-14 | -2.8288987567e-15 |
| 2_0_1 | 1.0130367137e+2 | 5.1989945402e+2 |
| 2_1_0 | 4.9798023152e-24 | -4.6083654483e-27 |
| 3_0_0 | 1.4837700014e+3 | 3.3553505474e+1 |
Subtotals 2160.027411906781, 632.6737227027791; combined 2792.7011346095596; direct mismatch 0; factor mismatch 4.884981308350689e-15, 2.842170943040401e-14, -6.750155989720952e-14, 0. Angular norms 3.632098774836766e-15, 9.414880744977925e-14, 1.8368109426500306e-11.

| signed material pressure jerk term | endpoint U | endpoint V |
|--|--:|--:|
| ap3_pttt | 9.017920936437 | 8064.429229329 |
| ap3_3Uptt | 114.2838356680 | -24141.15650595 |
| ap3_3UUpt | -15.00498819477 | 24795.75260677 |
| ap3_UUUp | -6.335916778108 | -8582.562848776 |
| ap3_3apt | -61.88608138681 | 950.4789094106 |
| ap3_3aUp | 45.19611497601 | -933.6186599670 |
| ap3_a1p | 2.369884486245 | -72.13264263083 |
| signed AP3 total | 87.6407697069644 | 81.1900881797699 |

Absolute contribution sum 254.09474242633402, 67540.13140283286; anchored recurrence avoids the huge Eulerian/transport subtraction directly. Native artifact [17870653718](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51842708480/artifacts/17870653718).

## Full signed third derivative terms t=0.60000

| derivative orders (first factor, geometric L, third factor) | first triple | second triple |
|--|--:|--:|
| 0_0_3 | 3.3517573773e+1 | -4.5903902658e+2 |
| 0_1_2 | -2.3491735208e-26 | -1.1770165428e-23 |
| 0_2_1 | -3.2549830538e-15 | -4.3968514075e-14 |
| 0_3_0 | 1.4308220243e-14 | -1.7548933923e-14 |
| 1_0_2 | 4.8791562494e+2 | 1.0014495469e+2 |
| 1_1_1 | 1.7817529488e-26 | -4.0121736837e-26 |
| 1_2_0 | -8.8217535263e-14 | -3.2192837224e-15 |
| 2_0_1 | 6.2171749309e+1 | 4.8813034904e+2 |
| 2_1_0 | -4.2590977650e-24 | 9.6968738658e-27 |
| 3_0_0 | 1.0257480138e+3 | 2.0652711169e+1 |
Subtotals 1609.3529617760619, 149.8889883136856; combined 1759.2419500897474; direct mismatch 2.2737367544323206e-13; factor mismatch 2.220446049250313e-16, 1.4210854715202004e-14, -1.4210854715202004e-14, 9.094947017729282e-13. Angular norms 2.2043531227919865e-15, 2.1584911315454468e-13, 5.1425439964572405e-11.

| signed material pressure jerk term | endpoint U | endpoint V |
|--|--:|--:|
| ap3_pttt | -10.52333656892 | 11843.33835376 |
| ap3_3Uptt | 159.8381534808 | -34855.31076112 |
| ap3_3UUpt | -41.56668748761 | 34859.44045072 |
| ap3_UUUp | -0.04470086239004 | -11698.43748235 |
| ap3_3apt | -55.56253602984 | 850.7963555657 |
| ap3_3aUp | 44.22007443112 | -856.1037657039 |
| ap3_a1p | 3.744450652361 | -77.31358727963 |
| signed AP3 total | 100.10541761553506 | 66.40956358876608 |

Absolute contribution sum 315.4999395130496, 95040.74075649814; anchored recurrence avoids the huge Eulerian/transport subtraction directly. Native artifact [17871212961](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51842708480/artifacts/17871212961).

The two sampled f‴ values are positive, and measured f″ rises from ~17.2420 to ~103.7577. No proof that f‴ remains positive or no unseen extrema. All eight prescribed external range membership checks pass numerically (minimum margin1.36236). No global regularity, no changed frozen prediction, no new energy debit. Dense near-event replay 51840558588 still running; no full fields from .58–.59 awaited claimed.
