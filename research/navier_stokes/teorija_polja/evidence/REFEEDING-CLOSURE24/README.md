# REFEEDING-CLOSURE24

No new DNS. Six original streamed ZIPs, verified by manifest SHA-256 and ZIP CRC. TG64 matched half step is shown at native cadence and decimated to identical common timestamps; RANDOM42 at 32³/48³/64³ shares the original protocol; extreme96 is only the actual saved prefix of a canceled workflow (T=2.6648), not a completed T3 trajectory. Command-line ZIP order is arbitrary:

```sh
python replay.py --manifest manifest.json --zip tg64=/path/to/tg64.zip --zip tg64_dt2=/path/to/tg64_dt2.zip
python check_refeeding24.py
```

All integrals below use dτ=Zdt, F=(B-D)/Z², A=(B'−D')/Z³. `C_epsilon` is the maximum over all partial times of the **signed** accumulated active A−(2−ε)F², including initial zero. It is not the final signed excess or positive-only excess. F, A, Z are linearly interpolated in physical time; signs are clipped at roots, stationary points split, and polynomial products integrated with Simpson's exact cubic rule on each subinterval. `recharge.csv` lists positive Fτ intervals split by frontier/active/inactive boundaries, with durations, doses, peaks, and boundary flags. The inactive channel is increase of **raw F**, not increase of F+ or J+. These are sampled diagnostics, not intersample continuum error certificates.

| Archive | Active ∫(Fτ)+ | Signed active ∫Fτ | Peak signed C(.5) | Final signed excess (.5) | Inactive raw ∫(Fτ)+ |
|---|---:|---:|---:|---:|---:|
| TG64 | .1685213470 | +.000002978 | .192251803 | .092492733 | .019150464 |
| TG64 half step, common | .1685213467 | +.000002980 | .192251803 | .092492735 | .019150461 |
| RANDOM42 64 | 0 | 0 | 0 | 0 | .072985514 |
| Extreme96 prefix | .038863505 | +.000000570 | .042716655 | .015405999 | .003444913 |

TG64's two active wave endpoints close; finite residual is numerical, not a physical net increase. The below-record second wave has positive variation .003761315 during t=2.00856–2.09580 (energy-clock 3.0241); inactive gain .00440365 precedes its onset, and a later inactive gain .00474671 does not create a third wave by T3. Positive-only excess at ε=.5 is .196023637, distinct from both cumulative peak and endpoint. RANDOM42 64 has no sampled active wave, although the inactive raw F recovery matches 48³ closely and the finest tail is .06576%. Max enstrophy tails for TG and extreme are about 11.29% and 13.67%; no spatial proof. The proof note distinguishes scalar relaxation, exact NS identities and the open causal deficit criterion.
