# Relative scale contraction: native jets and separate trace estimates

σ=−d′/d, χ_rel=(d″/d)/σ² when σ≠0. Identity σ′=σ²(1−χ_rel)=−(log d)″. No reset of history or assertion of global monotonicity. Native full Fourier jet calculations from run 51848330194 are separate from trace-only finite differences. Actual record branch requires true M=Z locally and positive Z′; frozen requires a strictly greater previous true record and local constancy, and jets depend on its actual value. At max switching, handle one-sided derivatives; no second derivative assumed. On all native samples, H>0 and M_sample=Z; tested frozen branch uses the same hypothetical sampled value. Actual continuous record unverified.

| t / grid | branch | σ | χ_rel | σ′ |
|--|--|--:|--:|--:|
| 0.56150 / N192 | active_record_conditional | 1.928663954 | 0.3549076168 | 2.399578940 |
| 0.56150 / N192 | frozen_record_conditional | 1.908406970 | 0.3716180533 | 2.288577834 |
| 0.60000 / N192 | active_record_conditional | 2.015053408 | 0.4890542521 | 2.074664674 |
| 0.60000 / N192 | frozen_record_conditional | 1.992951921 | 0.5097330605 | 1.947270352 |
| 0.72625 / N192 | active_record_conditional | 2.192540657 | 0.5552970378 | 2.137791436 |
| 0.72625 / N192 | frozen_record_conditional | 2.152723928 | 0.5998959633 | 1.854170253 |
| 0.07305 / N224 | active_record_conditional | 32.65391407 | 0.8785958808 | 129.4505540 |
| 0.07305 / N224 | frozen_record_conditional | 32.65373232 | 0.8786036268 | 129.4408537 |

## Trace-only estimates

1535 central quadratic divided-difference estimates from 1677 actual telemetry samples, with 1605 log-d intervals in 70 lanes. With h1=t_c−t_left, h2=t_right−t_c, slopes s1,s2 of log d, use L′_est=(h2 s1+h1 s2)/(h1+h2), L″_est=2(s2−s1)/(h1+h2). Thus σ_est=−L′_est and χ_rel_est=1+L″_est/σ_est². These approximations do not establish pointwise derivatives or any sign between samples. Record lower-bound/prefix caveats inherited from archive. Spacing quality filter hmax/hmin≤4 and no marked missing-prefix gap is a display restriction, not a certified error estimate.

| subset | count | χ<0 | 0≤χ<1 | χ≥1 |
|--|--:|--:|--:|--:|
| all | 1535 | 1382 | 153 | 0 |
| spacing≤4, no marked gap | 1527 | 1376 | 151 | 0 |

Extrema after spacing filter: σ_est [.2137046,32.7675716], χ_est [−338.7800457,.88350735]. Very negative χ in seed4 at t=.01 across three controls occurs with small σ≈.2137; normalization amplifies finite-difference curvature and does NOT prove extreme physical response. Largest χ on extreme N224 at t=.07395, ν=10⁻⁸. At exact native extreme t=.07305, central estimate .8785837155 vs actual active conditional .8785958808; differences numerical, not rigorous. All selected trace central H>0 and M_sample changes across each triple. Thus no evidence about H-negative or actual frozen/switch episodes.

## Noncausal descriptive diagnostic associations

| central sign | count | χ<0 | 0≤χ<1 |
|--|--:|--:|--:|
| H positive | 1527 | 1376 | 151 |
| S′ positive | 1381 | 1307 | 74 |
| S′ negative | 83 | 69 | 14 |
| pair pressure positive | 957 | 943 | 14 |
| pair pressure negative | 507 | 433 | 74 |

63 rows lack pair/S′ metrics (extreme). Pooled descriptive Pearson correlation χ_est with H = .08359, S′=.18013, pair pressure=−.09901, across heterogeneous configurations, repeated controls, and unequal samples. This is not a causal or statistical independence analysis; no matched scalar pressure or R_rem source reconstructed. No universal feedback claimed. No ¾D₃ spent.
