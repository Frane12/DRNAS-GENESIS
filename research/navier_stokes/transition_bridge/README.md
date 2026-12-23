# DRNAS transition bridge — adaptive N96 m1

Same previously used localized periodic curl packet m1, ν=.00265,
E0=.5 volume-average, [0,2π)^3, unforced, launched from its exact
trigonometric initial field. No remapping of a late coarse state. Paired
N96 controls (T3.2 and T1.12 with half-step cap); the initial Fourier
field independently agrees with the prior definition at N20. This run
does not by itself establish the second packet m2 or ℝ³ conclusions.

RK4 Fourier-Leray method; exact quadratic dealiasing via strict
componentwise box K=floor((N−1)/3). Adaptive cap from start-of-step
velocity: Δt=min(time to next sample, factor*min(.004,.36/(K max_x
sum_i |u_i|),.5/(3νK²))). Factor .5 halves every unconstrained cap;
both lanes hit the same global saved times. All actual steps are logged.
No claim of formal CFL guarantee for continuum. Same N96/time comparison
ends at T1.12 and cannot validate a later event.

Predeclared descriptive gates: tail_D≤5% and tail_Z≤1%, using properly
weighted rFFT radial marker |k|>.8K. A sampled downcross bracket should
have both endpoints eligible; eligible H≤0 at ≥3 saved times spanning
≥.32 is needed for a sustained sampled sign. This is not sufficient
for a continuum event: spatial/temporal agreement is additionally needed.
Positive final H means right-censored active episode; a large late tail
or a projection defect is not evidence of physical decay. Any empty,
partial, or failed lane remains explicitly marked; no imputed result.

Signed anchors: actual B=Sω, pressure Hessian, mixed C, vector heat and
longitudinal heat, record-normalizer, full Eulerian/frozen vs Galerkin
tangent, distinct quadrature defect from |B| weights. These are not a
pure recent high-high mask. Sparse anchors cannot claim a resolved
time lag; compare actual matched times. Native checkpoint after every 20
steps atomically written as latest-step.npz, while signed anchor state
saved separately. A same-resolution resume only accepts exact n,m,ν,
dt cap and factor, into a new output directory; no automatic continuation
from stale, differently truncated, or unresolved coarse data.

Local replay:
  python -m pip install numpy==2.3.5 scipy==1.17.0
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python adaptive.py --n 96 --workers 2 --T 3.2 --out primary
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python adaptive.py --n 96 --workers 2 --T 1.12 --factor .5 --out half
  python check_lane.py primary --complete
  python audit.py --primary primary --half half --n64 path/to/archived-original-n64-m1.csv

Actual Cloud preflight before exec disconnect: N96 signed t0 >4K padded
float64 succeeds, 1.61 GiB peak RSS. N96 primary reached saved t=.16
after 102 adaptive steps (~60.5 s), H=.0943034433723, tail_D≈2.91e−18;
half reached t0 only. No Cloud downcross observed. CI is the proposed
durable execution, not a result or claim it has already run.
