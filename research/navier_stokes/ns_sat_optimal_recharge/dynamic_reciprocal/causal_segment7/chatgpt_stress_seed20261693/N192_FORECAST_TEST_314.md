# Frozen forecast experiment: N192, 2.78–3.14 (first stage)

**Numerical diagnostics only.** Frozen prediction was committed before this run (`N192_FORECAST_350.csv`, commit c79cf80d4b809bd0f13c024ebad5b9a64fedc5e1). Same spectral Galerkin model, seed 20261693, ν=0.0002, dt=0.006, same 192³ Fourier checkpoint t=2.78 with entire past history retained. No retuning, no new perturbation. First stage:

```sh
python ns_second_continue_long.py 192 .006 3.14 20261693 /tmp/ns_second_cont_192_0.006_2.78.npz
```

| t | aug predicted | aug actual | actual increment | Y actual | Z actual |
|---:|---:|---:|---:|---:|---:|
| 2.84 | 932.609669 | 926.963629 | +0.152321 | 4.928851 | 13.145936 |
| 2.90 | 937.129608 | 918.826774 | -8.136855 | 5.160980 | 13.751168 |
| 2.96 | 940.582283 | 902.287952 | -16.538823 | 5.407914 | 14.385100 |
| 3.02 | 943.147002 | 877.934566 | -24.353385 | 5.673917 | 15.049783 |
| 3.08 | 944.975848 | 851.417892 | -26.516675 | 5.962687 | 15.747675 |
| 3.14 | 946.197656 | 829.344491 | -22.073401 | 6.283484 | 16.482057 |

**The forecast failed on the ledger reversal timing.** Actual first negative sampled increment is on [2.84,2.90], not [3.26,3.32]; the sampled max so far is 926.963629 at 2.84, not the forecast peak of about 947.24 at 3.26. At 2.84, observed S increased 6.524574 vs forecast 11.994795, and Ib changed −6.372253 vs forecast −6.196435. Thus most early error is in the positive S increment. At 2.90 S itself drops, whereas the frozen S increment model remained positive. By 3.14 the ledger forecast error (actual minus predicted) is -116.853165490. No model refit. At the final sample Y is 6.283483754 (positive), Z=16.482056642; both increase compared with initial Y=4.708819787, Z=12.567796059. Stretching P 5.875538260 → 8.454368903; viscous cost νA 1.166718473 → 2.170885148, so relative viscosity cost increases from 0.198572186 to 0.256776724, but physical enstrophy production does not reverse. Signed diagnostic aug is not physical energy. Energy quadrature residual -2.7248530412e-08. Tail proxy 1.75700021e-05 grows, and the computation never had established spatial convergence; no claim of continuum sign, local temporal enclosure, singularity or global regularity. Binary checkpoints remain local. The next stage is the same-grid continuation to 3.50.

## Raw console records

```text
CONTINUATION_START {"N": 192, "N0": 192, "t": 2.78, "prior_Ib": 125.56718506384587, "prior_aug": 926.8113081123666, "U": 0.9939417768575027, "Z": 12.567796059138812, "A": 5833.592367398132, "P": 5.875538260063922, "Y": 4.708819786584296, "chi": 148.15788499614823, "X": 123.76804342292603, "z": -11023.463902960331, "H": 7659.264286369651, "S": 1644.4461940604872, "G1": 142.15960650048623, "f": 0.7442891848144713, "tail": 8.11030234460077e-06}
{"t": 2.84, "chi": 141.69637386709425, "Ib": 119.19493186437325, "aug": 926.9636293774776, "S": 1650.9707685250708, "z": -12319.448754951007, "tail": 9.421737246663758e-06}
{"t": 2.9, "chi": 135.55265474914967, "Ib": 113.140227059613, "aug": 918.8267742436097, "S": 1648.8886181959633, "z": -14037.460861293619, "tail": 1.0939307961595462e-05}
{"t": 2.96, "chi": 129.7512174773057, "Ib": 107.42726211140018, "aug": 902.2879515392364, "S": 1638.0627604398026, "z": -16181.987808726386, "tail": 1.2542722974902809e-05}
{"t": 3.0199999999999996, "chi": 124.32985927847241, "Ib": 102.09340170517949, "aug": 877.9345664348822, "S": 1619.0432357416692, "z": -18526.529515156646, "tail": 1.4206518045053211e-05}
{"t": 3.0799999999999996, "chi": 119.28900329486667, "Ib": 97.13889416527962, "aug": 851.4178917196199, "S": 1597.4810685663067, "z": -21006.348648106577, "tail": 1.595268811459052e-05}
{"t": 3.1399999999999997, "chi": 114.70957079459427, "Ib": 92.64380033726398, "aug": 829.3444909467775, "S": 1579.90276162148, "z": -23400.498670079, "tail": 1.7570002132928653e-05}
SUMMARY {"N": 192, "dt": 0.006, "T": 3.14, "seed": 20261693, "initial": {"U": 0.9939417768575027, "Z": 12.567796059138812, "A": 5833.592367398132, "P": 5.875538260063922, "Y": 4.708819786584296, "chi": 148.15788499614823, "X": 123.76804342292603, "z": -11023.463902960331, "H": 7659.264286369651, "S": 1644.4461940604872, "G1": 142.15960650048623, "f": 0.7442891848144713, "tail": 8.11030234460077e-06}, "final": {"t": 3.1399999999999997, "Ib": 92.64380033726398, "aug": 829.3444909467775, "U": 0.9918636134719268, "Z": 16.482056641780932, "A": 10854.425741114987, "P": 8.454368902558144, "Y": 6.283483754335147, "chi": 114.70957079459427, "X": 121.3446459081245, "z": -23400.498670079, "H": 7362.261545284058, "S": 1579.90276162148, "G1": 108.96716733196449, "f": 0.7558166510368302, "tail": 1.7570002132928653e-05}, "min_chi": 114.70957079459413, "max_chi": 148.15788499614823, "max_tail": 1.7570002132928653e-05, "energy_res": -2.7248530411628363e-08, "positive_aug_steps": 1, "elapsed": 248.5898962020874}
```
