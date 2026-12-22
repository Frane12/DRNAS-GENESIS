# TRANSIENT20 spatial follow-up, final archived comparison

No new DNS. Independent SHA-256 and full ZIP CRC verification of the authentic [TG96 run 51124222427](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51124222427) and prior [TG64/64 half run](https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51106245630). TG96 initial field gate, evolution, same-time comparison and artifact upload all succeeded; amplitudes 2, ν=.01 and T=3; 96 and 64 base dt=.0025. Read all original signed stream rows; archive IDs and hashes pinned in script.

| Quantity | 64 | 64 half | 96 |
|---|---:|---:|---:|
| Second H>0 wave, interpolated crossings | 2.00856–2.16668 | 2.00856–2.16669 | 1.97972–2.17992 |
| Second production peak t | 2.1475 | 2.14875 | 2.1600 |
| D global peak t | 2.2725 | 2.27125 | 2.2500 |
| Total J+, identical node trapezoid convention | .184980075 | .184980075 | .185163854 |
| Second wave J+, endpoint-interpolated node trapezoid | .00003970718 | .00003970762 | .00014700477 |
| Maximum enstrophy edge tail | 11.2904% | 11.2904% | 2.9422% |

The second episode closes before the global dissipation maximum at all resolutions. Global J+ differs ≈0.1%, but second-wave dose becomes 3.70× larger, not converged. These J values are explicitly trapezoidal, and need not equal a separately exact integral of the interpolated F²Z. No positive terminal H or second-wave right censoring in these archives. At 96 H(3)≈−22.70; this alone says nothing about beyond T3.

On the exact same fixed physical interval [2.1475,2.166682245], 96³ B **still rises** (+.14161), while D rises +2.83023 and H falls −2.68862; 64 base B decreases −.28324, D rises +1.86272 and H falls −2.14596 (half closely matches). 96 own B-peak to closure: ΔB −.41352, ΔD +2.83053, ΔH −3.24405 (87.25% direct D rise). On the matched interval pressure −4.05171→−7.38669, deformation −19.97185→−22.66033, B viscosity −8.44257→−12.67547, and positive dissipation-stock recovery +11.92367→+18.28469. Signed exact production and dissipation channels are disjoint parts of H′; small projection/algebra remainders do not certify continuum errors or rule out compensating physical contributions. Geometric G decreases in the actual closing slice yet increases across the entire second wave. These are global periodic measurement channels, not a local orientational proof.

```sh
python replay.py TG96.zip TG64.zip TG64_HALF.zip
```
