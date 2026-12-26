# Full native event time jets: completed numerical audit

[Run 51841379950](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51841379950), all 3 lanes success; every lane actual order2 (no disk fallback), N192, K63, M512 >8K. Evaluates full generated Fourier support in projected u_t, u_tt and p, p_t, p_tt, no finite difference. Input remains numerical Fourier polynomial; these floating point jets are NOT a continuum enclosure. Independent dense-v-streamed N24 preflight max scaled error 3.4559e-11, both event jets included. Native checkpoint and material pair hashes in raw JSON.

| Event | t | f | f′ | f″ |
|--|--:|--:|--:|--:|
| rawPressure | 0.56150 | 3.081297230041 | -115.2090155743 | 17.24200192861 |
| rawPressure | 0.60000 | -1.317593058290 | -112.7516267624 | 103.7576504071 |
| Sprime | 0.72625 | 0.4324746301136 | -53.80762925041 | 96.67477371568 |

Existing independent native diagnostics for f agree to <4e−11 absolute on these three fields. Axial first and second triple product terms are differentiated algebraically before any bound. Term order: A″LB, AL″B, ALB″, 2A′L′B, 2A′LB′, 2AL′B′; second triple replaces A,B by C,D. Independent JS truncated series reconstructs all twelve terms from stored material endpoint jets and checks exact scalar factorization (capped h(u) longitudinal axis). The arithmetic is floating point; angular terms nearly zero as reflection demands. Tables label the two actual available fields; no claim that .58/.59 full-field jets existed in previous archive. Dense replay 51840558588 will provide new pre-event .586 holdpoint and near-event data only when actually accepted.

## Axial t=0.56150

| Signed term | first triple | second triple |
|--|--:|--:|
| A″LB | -9.4443079170e+1 | 2.4939603491e+1 |
| AL″B | -6.2191705287e-15 | 4.0087253058e-15 |
| ALB″ | -2.1386673383e+1 | 1.0054890918e+2 |
| 2A′L′B | -3.8510277907e-25 | 2.6379921384e-28 |
| 2A′LB′ | 5.0208333829e+1 | -4.2625092019e+1 |
| 2AL′B′ | 2.6410178084e-28 | -9.1924773060e-25 |
| subtotal | -65.621418723980 | 82.863420652592 |

Combined 17.242001928613, discrepancy vs direct f″ 1.421e-14, factor errors -3.109e-15, 1.421e-14, 2.700e-13. L′ norm 2.725e-15, L″ norm 2.483e-13, actual high-derivative transverse roundoff 6.685e-8.

## Axial t=0.60000

| Signed term | first triple | second triple |
|--|--:|--:|
| A″LB | -4.5548987653e+1 | 3.2470838972e+1 |
| AL″B | -1.1923516873e-15 | 1.4624111597e-15 |
| ALB″ | -1.3189373673e+1 | 9.0984897123e+1 |
| 2A′L′B | -6.0969729761e-25 | 5.7213394682e-28 |
| 2A′LB′ | 6.5275267006e+1 | -2.6234991367e+1 |
| 2AL′B′ | 5.7460791704e-28 | -1.0035868555e-24 |
| subtotal | 6.5369056798852 | 97.220744727199 |

Combined 103.75765040708, discrepancy vs direct f″ 0.000e+0, factor errors 4.663e-15, 1.421e-14, 0.000e+0. L′ norm 4.798e-15, L″ norm 1.247e-12, actual high-derivative transverse roundoff 1.475e-7.

These samples show positive curvature at both axial endpoints and in the expanding S′ jet. They neither prove sign throughout an interval nor bound supremum |f″|. Frozen forecasts unchanged, no additional dissipation debit. No conclusion of regularity.
