# GEOMETRIC-SUSTAINABILITY25

This replay measures the new cubic alignment stock, not an earlier angular Hölder quotient. It uses authenticated existing GEOMETRY02 Fourier fields from [run 50482286837](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/50482286837), seed17 and ν=.005, artifacts 17308616561 (128³) and 17314470683 (192³). Archive SHA and CRC come from GEOMETRIC-EFFICIENCY23. Both archives contain the initial field and one end checkpoint at t≈2. Global scalar streams establish a sampled enstrophy record M but cannot reconstruct the nonlinear alignment integrands. There is no estimate of the pointwise-in-time K* lifecycle, lifetime/reformation efficiency, residual prefix or viscous sign persistence. The bottom table shows endpoints only.

The exact analytic note defines W₃, W₄, turning, pressure projection and a joint viscous Hessian. Replay uses periodic spatial averages, reconstructs pressure Hessian from the Fourier Poisson equation, and compares native-grid quadrature to 256³ sampling of the same end field (not a rerun or 256³ trajectory). Positive-part nonlinearities are not band-limited. Joint Hessian is checked independently by the gradient-of-f times Fourier Laplacian form; discrepancy is reported, not an error certificate. These budgets are frozen full periodic RHS on archived Galerkin states, not derivatives actually measured on either projected trajectory. They are not ℝ³ numerical evidence. Both checkpoints have global F<0, so no active coercivity is tested.

| End checkpoint at 256³ readout | 128³ trajectory | 192³ trajectory |
|---|---:|---:|
| W₃ | 2673.06 | 2768.72 |
| Positive α share of enstrophy | 78.834% | 79.768% |
| Turning I | 4837.97 | 4817.92 |
| Pressure projection I (subtracted) | −9325.86 | −9489.74 |
| −ν D_f | −27420.03 | −32543.33 |
| Full frozen W₃′ | +1533.25 | −3644.54 |
| Physical R* (sampled M) | +.000952015 | +.000640004 |

Endpoint net stock derivative signs differ by *trajectory resolution*, unchanged by native versus padded readout. Positive signed residual coexists with negative global F at both available times, i.e. reformation supply is not ruled out merely by global enstrophy decreasing. At the finest displayed checkpoint the formal Hessian and Laplacian viscous forms differ by .0388% (128 trajectory .0528%). The analytical conditional criterion still requires a genuine same-flow uniform upper bound on signed residual prefixes. No new DNS or Actions workflow.

```sh
python replay.py --zip G128=/path/to/17308616561.zip --zip G192=/path/to/17314470683.zip
python check_geometry25.py
```
