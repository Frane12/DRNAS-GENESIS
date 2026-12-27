# N192 targeted geometric transition control
Same prior m1 periodic [0,2π)^3 packet, E=.5, ν=.00265. Both N128 lanes
were eligible through 1.36 and failed their first sampled tail gate at
1.44. This single spatial refinement probes beyond that time without
repeating earlier N96/N128 workflow paths or starting from interpolated data.
One actual N192 primary and independent factor .5 run from the exact
analytic t0. New resolution K63, signed padded 254³. Maximum horizon
T=2.0; native scalar cadence .08, strict sampled tail_D≤.05 and
tail_Z≤.01. First ineligible observation is saved; no later step is
taken. Spectral gates are descriptive, not rigorous error bounds.
Downcross in a bad row or positive H at end is not a resolved closure.

The driver loads the exact RK4 and scheduling overlay previously used,
and substitutes only an independently tested memory-bounded B diagnostic.
Native state padding embeds retained Fourier coefficients without
changing interpolation of the trigonometric field. Instead of storing
multiple simultaneous 3x3 padded tensors, stream contractions.
Actual full pressure Hessian via Poisson, mixed C, both vector heats,
record normalizer, full vs projected and quadrature retain their prior
meanings. Compare only common individually accepted rows. Do not equate
raw physical W^(1/3) with the normalized Bstock. No external inputs or
assumed λ scaling; no extrapolation to ℝ³.

Run-time preflight guards at least 8,000,000 KiB free available memory;
hosted workflow gives solver at most 310 min to leave time for posting
checksummed results or partial outputs. No N256 launch. Local replay
uses bash stage.sh, python staged/test_stream.py, and the actual
command in the dedicated workflow. Download both artifacts and use
existing geometric_transition_control/compare.py. An incomplete lane or
a near-limit job is not counted as a physical result.
