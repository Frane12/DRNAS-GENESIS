# DRNAS — blind 192³ spatial forecast LOCK
30 December 2026, 20:10–20:11 CET. Pre-run prediction sent to Frane before any N192 result was received. Baseline fixed at 32aeea902079838eb53cccc5107404e3987234b2. This is numerical extrapolation, no global proof or certified spatial bound.

Same 3D shear initial analytic field (sin y+.12 cos z,.12 sin z,cos x+.12 cos y), ν=.004, periodic cube, seed 0, no perturbation, fresh start, N192, dt_divisor=2, target t≈4.

Assume approximate second-order spatial error at matched physical times. The ratio of grid spacing squares for successive gaps is
(160^(-2)−192^(-2))/(128^(-2)−160^(-2))=0.54320987654321.
Apply it to the last observed 128→160 pair (do not use any N192 data):
- Relative full H² gap 160→192 near second doubling, predicted 0.00570234 = **0.57%**. Earlier last gap .01049749. Same staggered Fourier alignment, ambiguous Nyquist removal explicitly tracked; compare matched time based on true saved fields and small actual native tangent alignment, not different terminal times.
- Z at matched t=4 (archive half-norm) predicted **2.21926** (raw calculation 2.21926277854).
- First negative crossing of Y' predicted **t≈3.9243** (raw calculation 3.92431897886). The crossing is a numerical interpolation and may not continue to follow the same apparent second-order trend.

These are prospective point predictions, not acceptance thresholds. All deviations and failures must be retained. No change of the strict 1e−6 H² gate. No global proof, no 3/4 D3 debit. Evaluate only after verifying actual archive parameters, hash, and equal physical time.
