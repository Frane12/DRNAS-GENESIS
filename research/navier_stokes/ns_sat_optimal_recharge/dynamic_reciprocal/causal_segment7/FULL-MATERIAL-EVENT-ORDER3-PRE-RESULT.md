# Actual third-order event jet on axial N192 t=.5615

[Successful native audit](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51842708480), job 160276939095, [artifact](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51842708480/artifacts/17870653718). Native full field has exact nonzero support K=41, 288359 active modes, from native N128 field zero-padded into N192. Progressive full-support grids M=180,250,360,432; M=432>10K. Actual full order3 no fallback. Independently centered-frame full order3 for both endpoints. Standard f,f′,f″,f‴ = 3.0812972300049273, -115.2090155867582, 17.242016155269212, 2792.7011346095596. Anchored = 3.081297229999059, -115.20901558725737, 17.242016164160205, 2792.70116647704. Differences = -5.8681948189587274e-12, -4.991704827261856e-10, 8.890992830856703e-9, 0.00003186748017469654. Independent dense N24 reference max scaled 1.61e-9, anchored reference 1.63e-12.

## Signed third material pressure derivative

| term | endpoint U (x component) | endpoint V (x component) |
|--|--:|--:|
| ap3_pttt | 9.017920936437 | 8064.429229329 |
| ap3_3Uptt | 114.2838356680 | -24141.15650595 |
| ap3_3UUpt | -15.00498819477 | 24795.75260677 |
| ap3_UUUp | -6.335916778108 | -8582.562848776 |
| ap3_3apt | -61.88608138681 | 950.4789094106 |
| ap3_3aUp | 45.19611497601 | -933.6186599670 |
| ap3_a1p | 2.369884486245 | -72.13264263083 |
| signed sum | 87.6407697069644 | 81.1900881797699 |

Endpoint V absolute sum 67540.1314, signed 81.19009; cancellation ratio ~832. Anchor formula avoids that Eulerian-to-material subtraction structurally.

## Third derivative of both triple products

| derivative orders (A,L,B) or (C,L,D) | first | second |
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

Subtotals 2160.027411906781 and 632.6737227027791, combined 2792.7011346095596; scalar factorization 3.081297230004932, -115.20901558675817, 17.242016155269145, 2792.7011346095596, angular norms 3.632098774836766e-15, 9.414880744977925e-14, 1.8368109426500306e-11. Positive local f‴, not an interval guarantee or a bound on curvature extrema. Standard versus anchored f‴ difference 3.19e-5, not a rigorous error enclosure; previous conservative full-M512 order2 jet showed f″ 17.24200192861271, discrepancy ~1.42e-5 from the new representation. Same native field, distinct legitimate floating-point contractions. Frozen predictions and 3/4 D3 ledger untouched.
