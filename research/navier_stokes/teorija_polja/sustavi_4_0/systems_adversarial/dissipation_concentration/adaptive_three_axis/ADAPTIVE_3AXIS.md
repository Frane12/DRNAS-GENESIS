# DRNAS – Troosni adaptivni kontrolor: puni 3DNS rezidual

Base main 09640ccb (uhvaćeni vremenski numerički slom), CORE 0.45
and supplied DRNAS_Dirac_3DNS(1), DRNAS_Znanstvena_sinteza_3DNS(1).
Periodic 2π box, unforced NS after initial jump, arbitrary supplied
finite solenoidal Fourier tensor, all three velocity components.
This controller is domain- and resource-explicit; not proof of
global NS regularity, not a universal terminating algorithm.
¾D₃ untouched. PASS means finite numerical thresholds on the tested path,
not interval-certified continuum validation.

## 1. Three independent gates

INPUT: verify exact complete centered Fourier array, Hermitian symmetry,
divergence; count discarded initial E/Z/P from original modes before
starting. No silent cut, no projection unless acknowledged (roundoff
projection included in initial defect). If input spectrum is unknown
return UNKNOWN_INPUT. If required cut exceeds resource cap return
UNKNOWN_LIMIT. For a finite polynomial, expand Kx,Ky,Kz to include ALL
nonzero input modes. Infinite inputs need a proven independent tail.
For a periodized Gaussian use lattice sums, not the R³ integral. For an
R³ isotropic projected Gaussian, spherical high-frequency fraction in
||D^m v||₂² is regularized Γ(m+3/2,σ²K²)/Γ(m+3/2). Component cutoff
upper bound is that spherical K fraction; this is only an initial tail.

SPACE: on the same polynomial state compute full quadratic u×ω and
Leray projection on a box padded beyond 4K in EACH axis. Compare full
RHS outside retained modes with the retained RHS. P-tail from |k|⁴|û|².
Disjoint 8 sectors labeled by which frequency coordinates exceed their
cuts, no double count even for oblique modes. Track full spatial tensor
Σkkᵀ|û|², out tensor and tail tensor. Independent axes get refined if
they account for meaningful sector contribution. Changing cutoff zero-pads
the same retained state, never reinitializes history; this does NOT recover
previously lost modes. Original input gate and slab residual prevent
that loss being mislabeled as zero error.

TIME: step-doubled RK4 H¹ local estimator, stage power and discrete energy
defect, reject before moving history. Hermite polynomial reconstruction
on accepted candidate (endpoint states and retained RHS). Evaluate full
NS residual over the whole slab, not only endpoints. Split residual
modes into retained time defect and excluded spatial sectors. Additional
slab gate halves time or increases indicated spatial axes before acceptance.
For degree-3 time reconstruction, full quadratic RHS has degree≤6,
and squared Fourier L²/H¹/H^-1 residual has degree≤12 in time.
Seven-node Gauss–Legendre integrates this exactly in exact arithmetic.
FFT padding yields the exact quadratic convolution in exact arithmetic.
Floating point implementation is NOT interval-verified. Thresholds
are heuristic tolerances, no guarantee of universal termination.

Stored complex-component slots = 3∏(2K_i+1). For real velocity with
fixed mean, independent real spectral solenoidal degrees of freedom
=2[∏(2K_i+1)−1]. Cap is explicit resource guard, not a physical limit.

## 2. Analytic a posteriori test (not guaranteed to pass)

Let v(t) be the piecewise Hermite approximation, solenoidal, continuous
across accepted steps and zero-padding lifts. On each slab let
r=v_t+P(v·∇v)−νΔv (full physical residual), all mean-zero errors.
For actual smooth solution u, e=u−v,
x=Σ_{k≠0}|ê_k|/|k|, y=Σ_{k≠0}|k||ê_k|, A=Σ|vhat_k|.
Solenoidal convolution, triangle and Cauchy give
 x′+νy≤xy+2A√(xy)+||r||_{X^-1}.
If x≤ν/2, Young gives
 x′+(ν/4)y≤(4A²/ν)x+||r||_{X^-1}.
On a slab, cubic Bernstein coefficients bound A by their maximum Wiener
norm. With the full squared residual time integral, Cauchy provides
∫||r||_{X^-1} ≤ min(
 sqrt(h Σ_{k≠0}|k|^-2 * ∫||r||₂²),
 sqrt(h N_modes * ∫||r||_{H^-1_hom}²)).
Thus recurrence x_end ≤ exp(4h Amax²/ν)(x_start+Rbound); if strict
bound <ν/2 on every slab, then ∫ y finite. Together with ∫X^1(v) finite,
this bounds ∫||∇u||∞ and permits local continuation across horizon by
the ordinary NS energy estimate. Initial input defect must be included.
Exact or interval-certified coefficient/residual bounds would make this
a mathematical finite-time sufficient criterion. Our computed candidate
uses floating data only, not a rigorous interval certificate. On strong
fields the exponential bound is extremely pessimistic; a failed test
does not establish singularity.

Separately, relative L² energy gives
 d||e||₂/dt≤||∇v||∞||e||₂+||r||₂
for smooth prefixes, so per-slab recurrence with
Gmax≤|K| Amax and sqrt(h ∫||r||₂²) is a conditional L² error enclosure.
This does not itself ensure H¹ regularity. Neither gate spends ¾D₃.

## 3. Actual tests

Final slab-gated controller, cap=14 each axis:
|case|time reached|initial K|final K|result|finer fixed-reference relative H¹|
|---|---:|---|---|---|---:|
|ABC exact heat|.2|2,2,2|2,2,2|PASS|1.15e-14|
|shear 2D3C|.25|3,3,2|3,5,2|PASS|.003635|
|oblique 3D|.15|5,4,3|14,13,10|PASS|.003605|
|random 3D|.18|3,3,3|7,7,10|PASS|.004212|
|small 3D|.18|3,3,3|3,3,3|PASS|.000456|
|K5 opt09|.1075 of .2|7,7,7|14,14,14|REFINE_LIMIT|—|
|projected Gaussian jump|.0359375 of .05|9,9,9|14,14,14|REFINE_LIMIT|—|

The extended pilot (v2, full slab residual measured but not yet used
as rejection): at cap22 K5 reaches .175 of .2 and remains REFINE_LIMIT;
oblique projected impulse reaches .05 at 22³ cutoff (PASS_NUMERIC_GATE,
no independent finer reference). Terminal values in JSON. No claim
initial Gaussian is exact infinite Gaussian; finite projected input
used, mean removed, amplitude normalized. It is not the R³ axisymmetric
global swirl-free theorem from the PDF.
Reference solutions take independent fixed finer cutoffs from original
input. These are comparison paths, not certified truth. Only small case
passes the floating-value Wiener a posteriori candidate threshold.
ABC compared also against analytic heat decay; its pessimistic Wiener
bound does not pass despite known exact heat evolution.
Permutation test cyclically rotates coordinate axes AND velocity:
3,5,2→5,2,3, relative field discrepancy 3.68e-17. Zero data remain zero.

## 4. Two deliberate adversaries

Hidden input triad, exact on periodic box. r=(1,2,3), p=(10,10,10),
q=r−p; a=(1,−1,0)/sqrt2, b=(1,−2,1)/sqrt6.
Initial U=a cos(p·x)+b cos(q·x), control V=b[cos(p·x)+cos(q·x)].
Same scalar power at every mode; both solenoidal. Coarse cutoff 3 sees
identically zero and hence even padded coarse RHS zero. Input gate
reports missing E=.5, Z=123.5 and P=31909, requires K≥10 all axes.
Complete retained input yields sine low-mode derivative exactly
−b/(2sqrt2) for U; zero for V (independent computation below 1e-12).
No aliasing, no external forcing after initial data. Resource cap8
returns UNKNOWN_LIMIT, not false PASS. Input without completeness
returns UNKNOWN_INPUT. CLI on arbitrary complete finite small data PASS.

Also implicit midpoint of a heat mode at z=ν|k|² dt=4 has exact discrete
energy ledger but amplitude −1/3 rather than exp(−4)=+.0183156.
This is a method counterexample to relying only on energy, not an
allegation about our RK4. Hence independent time and residual tests.

## 5. Usage
python3 adaptive3.py oblique
python3 adaptive3.py K5 22
python3 initial_gate.py
python3 permutation_check.py
python3 arbitrary_input.py small_input.npz --finite --nu .2 --T .18 --dt .08 --cap 12
Arbitrary input NPZ uhat shape (3,2Kx+1,2Ky+1,2Kz+1) centered signed
Fourier modes, normalized coefficients. --finite means this entire
polynomial is the declared initial state. No silent inference about
unprovided higher modes. This is a research prototype for CORE integration.
K5 cap22 pilot used v2 source preserved. Runtime output JSON contains
all rejected refinements, accepted slabs, tensors, initial and time gates.
No assertion all smooth initial fields finish all horizons.
