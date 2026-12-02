# NS-OSC-07/08 — adversarial tests
Research-only, no production changes; stacked on OSC-06. Original unforced
incompressible periodic Navier–Stokes, nu=1, normalized volume. Use rotational
form, Leray projection, strict 2/3 de-aliasing. A CI pass means execution, not proof.

## OSC-07
Four phase-search jobs (amplitude 1 or 4, two fixed random seeds). A fixed
noncoplanar eight-mode transverse spectrum is normalized to the original
kinetic energy times amplitude squared. All 65 screening candidates have
identical E,Z,viscous enstrophy dissipation; only Fourier phases change.
Rank by initial stretching, keep worst and strongest, matched zero-phase
control and independent held-out phase. Compare original four-mode datum
separately (not same spectral shape). Evolve; select by peak local vorticity
and enstrophy amplification; repeat temporal and spatial refinement separately.

## OSC-08
At lambda=1,2,3,4 construct curl_y(chi A) with y=lambda*x, smooth compact
radial cutoff and the original four-mode vector potential. Fixed physical
normalized energy E=3076 for every lambda, unlike global periodic tiling.
The continuum initial field is smooth and divergence-free by construction;
sampling and spectral truncation are separately audited. Initial snapshots
at N=16 lambda,24 lambda,32 lambda report energy and enstrophy retained,
P/lambda^(9/2), D/lambda^4, Z/lambda^2, m'/(Zm), reverse-sign control.
After sampling, normalize E exactly numerically. Test short rescaled times
T=0.12/lambda^(5/2), not claims of late decay. Coarse/time/space evolution
and sign-reversed control; retained energy is not a substitute for derivative
convergence. The positive initial stretching scales differently from
viscous dissipation, which can challenge instantaneous energy-clock bounds.
A sequence of initial data is not one singular trajectory.

## Measurements
RK4 balance quadrature E'=-2nu Z, Z'=P-D, m=Z/E, signed and positive
concentration rates; independent initial physical strain integral; sampled
omega infinity and BKM integral, high-shell enstrophy, finite prefix
coefficient, numerical budget errors, separate refinement comparisons.
Exact shear/heat control before every job. A 2% agreement flag is purely
a numerical diagnostic and not required for workflow execution success.
All results, including unfavorable and underresolved cases, are retained.
No continuum error certificate, no automatic merge, no universal claim.
