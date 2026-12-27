# HANDOVER29 completed 64³ / 64³ dt/2 / 96³ replay

GitHub Actions 51148077814. Audit script audit_all.py consumes the four official ZIPs; SHA-256 and ZIP CRC are checked, and the matched summary fields are cross-checked against raw rows. Initial Fourier coefficient fingerprint agrees on all runs; native 64³ initial state archives are byte-identical across dt, and maximum difference at common signed-frequency locations against 96³ is 2.43e-16. Local diagnostic frames are the same 151 times, every .02, with padded readout 96³ / 96³ / 128³ respectively (readout is not a new simulation).

| Metric | 64 | 64 dt/2 | 96 |
|---|---:|---:|---:|
| t=3 enstrophy | 44.74747275 | 44.74747157 | 44.78438776 |
| t=3 physical H | 16.415335 | 16.415340 | 16.469588 |
| Dense sampled J+ | .0240017890 | .0240017868 | .0239824009 |
| First and only doubling time | 2.833899643 | 2.833899842 | 2.832904333 |
| Peak reported enstrophy tail | .03044654 | .03044661 | .00397092 |
| Absolute max frozen/projected W3′ gap | 1758.16753 | 1758.16755 | 547.54515 |
| Frozen W3′ positive rows | 151 | 151 | 130 |
| Projected W3′ negative rows (in H>0) | 58 (30) | 58 (30) | 61 (30) |
| Projected R* integral at doubling | .21979729 | .21979734 | .22257456 |
| Frozen R* integral at doubling | .26780848 | .26780851 | .23560453 |
| Projected R* integral at t=3 | .23493246 | .23493250 | .23815213 |
| Frozen R* integral at t=3 | .28747383 | .28747384 | .25248547 |
| Global Sg compensation | 98.83906% | 98.83906% | 98.83116% |
| Global Sg residual | +44.900354 | +44.900375 | +44.974189 |

The first and main activation windows persist. Only on 96³ a fourth (in order, second) tiny window appears at interpolated [1.113794,1.177827], peak H=.21124, J+ ≈3.46e−8 and no advancing record. It is not genuine continuum evidence; its discovery despite strong agreement in aggregate J demonstrates event-resolution sensitivity. The endpoint remains active in all three (right-censored, no plateau).

Stock pressure integral is positive .319259→.324157 and raw global pressure integral negative −439.668→−437.074 across 64→96. The stock K endpoint .05298537→.05345415; W3 1192.812→1228.799. Reported alignment transfer slack remains strictly positive at all sample times; this is the numerical evaluation of an analytic moment inequality. Max frozen direct/reconstructed derivative defect 75.43→36.80. Frozen full derivatives are evaluated on each run's own saved periodic Galerkin fields, not time advancement of a separate unprojected trajectory. Projection gaps shrink under this refinement but remain material. Two resolutions and a dt/2 test are not a continuum-limit certificate; no new run or proof of regularity is implied.
