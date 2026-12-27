# Completed frozen-forecast test through t=3.50 — N192, two sampled reversals

**Same numerical periodic Fourier-Galerkin trajectory, no continuum certificate.** The forecast was committed before this experiment at c79cf80d4b809bd0f13c024ebad5b9a64fedc5e1. First stage to 3.14 is documented in `N192_FORECAST_TEST_314.md`. Second stage, same seed 20261693, ν=0.0002, dt=0.006, same 192³ grid and checkpoint, with no reset or perturbation:

```sh
python ns_second_continue_long.py 192 .006 3.5 20261693 /tmp/ns_second_cont_192_0.006_3.14.npz
```

| t | aug forecast | aug actual | actual increment | Y actual | Z actual |
|---:|---:|---:|---:|---:|---:|
| 2.84 | 932.609669 | 926.963629 | +0.152321 | 4.928851 | 13.145936 |
| 2.90 | 937.129608 | 918.826774 | -8.136855 | 5.160980 | 13.751168 |
| 2.96 | 940.582283 | 902.287952 | -16.538823 | 5.407914 | 14.385100 |
| 3.02 | 943.147002 | 877.934566 | -24.353385 | 5.673917 | 15.049783 |
| 3.08 | 944.975848 | 851.417892 | -26.516675 | 5.962687 | 15.747675 |
| 3.14 | 946.197656 | 829.344491 | -22.073401 | 6.283484 | 16.482057 |
| 3.20 | 946.921411 | 810.130849 | -19.213642 | 6.637736 | 17.256898 |
| 3.26 | 947.239157 | 794.774268 | -15.356580 | 7.035004 | 18.076721 |
| 3.32 | 947.228499 | 786.367905 | -8.406364 | 7.481770 | 18.947112 |
| 3.38 | 946.954729 | 783.948025 | -2.419880 | 7.975205 | 19.873958 |
| 3.44 | 946.472664 | 784.376057 | +0.428033 | 8.508898 | 20.862409 |
| 3.50 | 945.828199 | 789.395754 | +5.019697 | 9.090755 | 21.917622 |

The central frozen prediction **failed** on the timing and size of the ledger reversal, and missed a second regeneration. First actual negative sampled increment is on [2.84,2.90]; sampled peak 926.963629377 at 2.84. Ledger falls to 783.948024652 at 3.38 (−15.42839% from sampled peak). S itself turns upward from the 3.32 sample: S(3.32)=1548.167691958, S(3.38)=1548.931258596. The ledger then has positive increments +0.428032572 on [3.38,3.44] and +5.019697061 on [3.44,3.50]. The observed recovery from sampled trough is +5.447729633. It is smaller than the preceding fall but still increasing at the final sample; no eventual cap is demonstrated. On [3.44,3.50], S increases +8.083369671 and Ib decreases −3.063672611. This is a genuine diagnostic bounce-back on a fixed numerical trajectory, not validated continuum regeneration.

At t=3.50, Z forecast 21.550965057 vs actual 21.917622395 (relative to actual, 1.67289%); Y forecast 8.052271021 vs actual 9.090754978 (11.42352%). Thus the physical scalar extrapolation was substantially closer than the normalized ledger, but neither proves long-time convergence. From 3.14 to 3.50, physical P 8.454368903 → 13.049090593, νA 2.170885148 → 3.958335614, Y 6.283483754 → 9.090754978, Z 16.482056642 → 21.917622395; both stretching and dissipation grow, with Y remaining positive. Relative viscosity cost at final is 0.303341876; U decreases from 0.991863613 to 0.989122938. Matched pressure z is negative at all sampled points. No physical enstrophy arrest is observed.

The 81 sampled rows retain the active-ledger endpoint check, max absolute discrepancy 6.3327716632e-05; this is only consistency of the time quadrature. Energy quadrature residual -1.3550986779e-07. Tail proxy 3.26990621e-05 grows; earlier spatial comparison was not converged. The prior dt/2 time control did not cover this new interval. New reversals and their times therefore require same-checkpoint higher-grid and dt/2 confirmation. No proof of local continuous-time sign, singularity, global regularity, or bound for arbitrary renewals. Binary checkpoints remain local. The full raw sample array and prediction comparison are archived separately; the original forecast is unchanged.

## Raw console records, second stage

```text
CONTINUATION_START {"N": 192, "N0": 192, "t": 3.14, "prior_Ib": 92.64380033726398, "prior_aug": 829.3444909467775, "U": 0.9918636134719268, "Z": 16.482056641780932, "A": 10854.425741114987, "P": 8.454368902558144, "Y": 6.283483754335147, "chi": 114.70957079459427, "X": 121.3446459081245, "z": -23400.498670079, "H": 7362.261545284058, "S": 1579.90276162148, "G1": 108.96716733196449, "f": 0.7558166510368302, "tail": 1.7570002132928653e-05}
{"t": 3.2, "chi": 110.49411551397768, "Ib": 88.51132159151808, "aug": 810.1308485823157, "S": 1564.8215980027642, "z": -25196.148020865174, "tail": 1.9197828098860333e-05}
{"t": 3.2600000000000002, "chi": 106.68023903542525, "Ib": 84.77856155223311, "aug": 794.7742681456567, "S": 1553.19777760539, "z": -26461.140834978494, "tail": 2.1069975119487256e-05}
{"t": 3.3200000000000003, "chi": 103.22444687641509, "Ib": 81.40228360995879, "aug": 786.3679045561909, "S": 1548.1676919581985, "z": -27974.47916418756, "tail": 2.329152912354486e-05}
{"t": 3.38, "chi": 99.96158502493627, "Ib": 78.21883706837349, "aug": 783.9480246521974, "S": 1548.9312585957905, "z": -30147.803611978863, "tail": 2.5886005482620386e-05}
{"t": 3.44, "chi": 96.73640628751541, "Ib": 75.07450881460156, "aug": 784.3760572238399, "S": 1552.5036194212048, "z": -32624.76916605318, "tail": 2.9139379396315627e-05}
{"t": 3.5, "chi": 93.59084086958377, "Ib": 72.01083620386932, "aug": 789.39575428452, "S": 1560.5869890926172, "z": -35700.185777309875, "tail": 3.269906210506608e-05}
SUMMARY {"N": 192, "dt": 0.006, "T": 3.5, "seed": 20261693, "initial": {"U": 0.9918636134719268, "Z": 16.482056641780932, "A": 10854.425741114987, "P": 8.454368902558144, "Y": 6.283483754335147, "chi": 114.70957079459427, "X": 121.3446459081245, "z": -23400.498670079, "H": 7362.261545284058, "S": 1579.90276162148, "G1": 108.96716733196449, "f": 0.7558166510368302, "tail": 1.7570002132928653e-05}, "final": {"t": 3.5, "Ib": 72.01083620386932, "aug": 789.39575428452, "U": 0.989122938025618, "Z": 21.917622395164546, "A": 19791.67807249912, "P": 13.049090592877342, "Y": 9.090754978377518, "chi": 93.59084086958377, "X": 120.69572973818562, "z": -35700.185777309875, "H": 7283.729588516572, "S": 1560.5869890926172, "G1": 88.05190834484567, "f": 0.8206749674539429, "tail": 3.269906210506608e-05}, "min_chi": 93.59084086958372, "max_chi": 114.70957079459427, "max_tail": 3.269906210506608e-05, "energy_res": -1.3550986778651172e-07, "positive_aug_steps": 2, "elapsed": 234.79976511001587}
```
