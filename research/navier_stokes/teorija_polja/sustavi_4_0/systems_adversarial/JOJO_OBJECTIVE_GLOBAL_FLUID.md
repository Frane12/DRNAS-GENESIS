# Global fluid physics: objective tensor recovery, not a scalar event

1 Jan 2027. Follow-up to JOJO_SIMULTANEOUS_3DNS_LEDGER.md (main 0eaba015). 
User priority: explain the global fluid before attempting a global regularity
theorem. All results retain the same full unforced 3DNS path, physical
orthonormal axes, positive viscosity, all projections and signed source
terms. ¾D₃ untouched. Neither periodic tests nor bookkeeping estimates
prove all-data regularity.

## Objective simultaneous event

For a fixed disjoint Fourier band B define
G_B = 1/2 ∫ ω_B⊗ω_B and K_B = 1/2 ∫ u_B⊗u_B.
Both are real symmetric positive semidefinite. The three diagonal values
alone do not determine their directional response; retain the six distinct
entries with the two symmetric copies represented only once in the trace.
For any unit b, bᵀG_B b is the directional enstrophy. The earliest sampled
all-direction recross relative to a preceding state G_B(a) is
G_B(t)−G_B(a) positive semidefinite, not tr(G_B(t)−G_B(a))≥0.
A changing arbitrarily chosen b(t) introduces an extra geometric derivative;
the PSD comparison uses the whole tensor in the same fixed coordinates,
independent of how the observer chooses axes. No eigenvector division at collisions.

For the pre-sheared genuinely 3D oblique field (ε=.002, ν=.0005), B=|k|≥4
on the complete finite Galerkin representation (unbounded tail in R³ is
not itself a bounded Fourier shell), base and fine records:
| control | scalar recross sample | eigenvalues of G(t)−G(0) at scalar recross | all-direction recross sample | eigenvalues there |
|---|---:|---|---:|---|
| 12×128×12 dt .01 | 4.68 | −.00136698, +.00051079, +.03885253 |4.69|+.00025022,+.00244367,+.08205313|
| 12×128×12 dt .005 |4.675|−.00307907,+.00043000,+.01726443|4.690|+.00025022,+.00244367,+.08205314|
| 18×192×18 dt .01 |4.68|−.00129379,+.00048751,+.03953231|4.69|+.00019775,+.00254043,+.08275203|

In dt=.005 control, earlier sample 4.670 has trace 3.882790502 < 3.891558532;
4.675 has trace 3.906173894. At 4.685 min eigenvalue difference remains
−.0000543636; at 4.690 it is +.00025022. These are sample brackets, not
rigorous continuum crossing intervals. At the high trough the dominant
direction changes from first to approximately third rotated physical axis;
the tensor is small and less anisotropic (fine eigenvalues .00011600,
.00012369,.00021132), so do not equate this aggregate eigenvector with
a material particle orientation. At recross the first axis again dominates.
This is a directional reorganization of the whole high-frequency field.

The tensor stock/source balance is integrated at all RK4 stages:
max errors 6.965e−10 base, 4.377e−11 half-step, 6.975e−10 fine.
The pointwise normalized joint nuclear norm bound below has max sampled
ratio .097195; integrated ratios to energy price about .01148 (positive)
and .02372 (nuclear) on the base and fine intervals to t=5.

## Exact joint kinetic/vorticity ledger and common physical budget

For any smooth unforced NS prefix on R³, use a countable disjoint
frequency partition with finite c_E,m and c_Z,m (defined below).
Write u_m=P_m u, ω_m=P_m ω, n=−(u·∇)u, N=Π_Leray n.
Define the symmetric nonlinear kinetic and vorticity response tensors
```
Q^E_m = sym ∫ (P_m N) ⊗ u_m
Q^Z_m = sym ∫ (curl P_m N) ⊗ ω_m
D^E_m = ν Σ_l ∫ ∂_l u_m ⊗ ∂_l u_m
D^Z_m = ν Σ_l ∫ ∂_l ω_m ⊗ ∂_l ω_m.
K'_m = Q^E_m − D^E_m ; G'_m = Q^Z_m − D^Z_m .
```
Both D tensors are PSD. For any symmetric test matrix B with op norm ≤1,
the pressure is in Leray exactly:
tr(B Q^E_m)=∫ Π_Leray(Bu_m)·n.
For the vorticity tensor,
tr(B Q^Z_m)=∫ curl(Bω_m)·n, since curl kills the direct pressure
and integration by parts is exact. Pressure remains in actual velocity evolution.

Let c_E,m=(2π)^(-3/2)(∫_{B_m}|ξ|^(−2)dξ)^(1/2) and
c_Z,m=(2π)^(-3/2)(∫_{B_m}|ξ|²dξ)^(1/2) (unitary Fourier transform).
The inverse-square integral is locally integrable in 3D, so no artificial
zero-mode division in continuum; on mean-zero finite torus omit exactly
zero wave number. Fourier Cauchy–Schwarz and Leray projection contraction:
```
||Π_Leray(Bu_m)||∞ ≤ c_E,m ||∇u_m||₂
||curl(Bω_m)||∞ ≤ c_Z,m ||ω_m||₂ = c_Z,m ||∇u_m||₂.
```
Thus taking the symmetric dual of the matrix nuclear norm and using the
full n (all three components, one velocity):
```
max( ||Q^E_m||_*/c_E,m, ||Q^Z_m||_*/c_Z,m )
 ≤ ||u||₂ ||∇u||₂ ||∇u_m||₂.
```
By Parseval the simultaneous ℓ² norm in m is ≤2√(2E) Z.
Integrating the norm gives one joint cumulative bound:
```
||(∫₀ᵀ max(||Q^E_m||_*/c_E,m,||Q^Z_m||_*/c_Z,m)dt)_m||₂
 ≤ [2√2/(3ν)](E(0)^(3/2)−E(T)^(3/2)).
```
No double accounting: neither the sum of two independent energy budgets nor
three independent component budgets was used. For a finite ball K the
constants are √K/(π√2) and K^(5/2)/(π√10). Arbitrarily small shells
are allowed provided the integrals and projection are understood as
above. The projected finite mode analogue uses the exact lattice sums.

For disjoint time intervals in each band, `tr[(G_m(b)−G_m(a))_+]`
and the analogous kinetic quantity are bounded by the integrated positive
part of Q: tr M_+ = max_{0≤B≤I} tr BM, and tr BD≥0. This covers all
directions together, even if a different direction is selected for each
interval. A moving direction's observer-induced derivative is not physical
work and must not be added as another source. Positive recovered masses of
both tensors may be bounded using the same normalized maximum budget.
Much finer moving shells are not excluded by the scale-dependent constants;
this is a rigorous accounting fact, **not an attempt to close all-data regularity**.

Actual replay of the same pre-sheared base path through t=5, 500 steps:
joint E/Z tensor storage closure 1.004e−10 / 6.965e−10; max all-stage
joint pointwise ratio .104520; integrated joint nuclear ratio .02610637.
Full kinetic pressure covariance is separately reconstructed from Poisson
at all stages; maximum absolute shell pressure trace 3.80e−19. A zero
pressure trace does not imply a zero pressure tensor. Pressure is never
dropped from the full state.


## Physical explanation: sustained shear unthreads and rethreads the phase

The observed primary mechanism is neither a reset nor a forced reversal.
In the special ε=ν=0 limiting shear, u_X=sin Y, u_Z=sin(X+β(t)sin Y),
β(t)=4−√3 t. Its phase modulation changes sign although the shear sign
does not. This is only a comparison mechanism; tested paths are positive
ν, nonzero ε and full 3DNS, with pressure and all three advective components.

For each velocity component c and harmonic axis d, project the actual full
velocity onto n_d=+1 to obtain a complex field f_{c,d} in the two transverse
phase coordinates. For each of those two phases l:
```
H = <cos(l) Im(conj(f) ∂_l f)>
M = <cos(l)^2 |f|²>
β_eff=H/M only when M safely positive.
H' = <cos(l) Im(conj(f_t)∂_l f + conj(f)∂_l f_t)>
M' = 2<cos(l)^2 Re(conj(f) f_t)>.
```
These are 18 simultaneous H/M channel pairs from ONE state, each evolved
by all three actual advection terms, pressure, viscosity and explicit retained
projection remainder. H and M are the primitive ledger; division at zero
is forbidden. Mean-d-axis shear −i k_d (u_d mean along axis d)f is a
**derived subterm** of the d-advection source, not a fourth advection.
This is a diagnostic projection, not a reduced surrogate integrator:
the complete native 3DNS state is stepped in time. All signed H′/M′ channels
integrated at the four RK4 stages with no state reset.

For the leading c=Z,d=X,l=Y channel, β starts at 4. On 18×192×18, dt=.01:
| t | actual measured β | high Z | event |
|---:|---:|---:|---|
|0|4|3.891558532|initial|
|2.05|+.448386008|.000451009610|high-Z minimum sample|
|2.31|−.001024311|.000573467241|phase sign-cross sample and total-Z minimum|
|4.68|−4.086816922|3.930284564|scalar recross|
|5.00|−4.636990037|5.381671071|further reconstruction|

The leading β derivative at t=2.05 from simultaneous X,Y,Z advection,
pressure and viscosity is −1.72847880, −.0000266253, −.00000155595,
−.00000353281, −.00044296327. At t=4.68 it is −1.72393520,
+.0000615664, −.00000607581, −.00000736166, +.00398812831.
It never requires reversing the main shear. Integrating β′ numerically
from node samples (diagnostic trapezoid) gives X −8.63854628,
Y +.0000207913, Z −.00000108720, pressure −.00000570525,
viscosity +.00154224285; actual β change −8.636990037.
Mean-X shear subterm integrates approximately −8.63856672.
Do not add it again. Fine minimum M=.11742370. Full H/M all-stage
absolute closure ≤2.462e−10 across all 18 channels; maximum retained
momentum reconstruction norm ≤4.692e−16. Coarse controls preserve the
dominant mechanism, but several tiny signed corrections vary by resolution.

### Why the high minimum precedes phase zero

For the *comparison family only* u_Z=A sin(X+β sinY), exact Bessel expansion
gives
```
Z_high=A²/4 Σ_{|m|≥3}(3+2m²) J_m(β)² .
```
The threshold |k|≥4 selects |m|≥3. Near β=0 the ideal high content
is proportional to β⁶, not β². For the actual full field take A²≈8M
and the measured β as a diagnostic reference, not a future-fitted
trajectory. Over t∈[0,5] relative RMS error of this reference vs actual
high Z is .253908% fine and .294453% base. At β≈0 the reference is
~5.13e−21 while full actual high Z=.000573467: even at nearly zero
dominant phase modulation, the other actual interactions retain a finite
high field. This residual explains why the exact high minimum need not
coincide with the dominant phase zero. A good overall relative RMS does
not certify a small relative error at the trough.

With ε=.015 (stronger physical coupling), matched coarse/fine controls show 
the high trough earlier (1.82 and 1.78), with actual Z_high=.01694988 and
.01940454. At sampled phase sign-cross 2.32 the actual high Z=.02521256 
and .03254595; sign-cross time hardly changes. Fine phase reference RMS
error grows to 5.02844% (coarse 11.76465%). Full H/M closure still ≤4.228e−9
fine, retained RHS remainder ≤4.696e−16. Maximum edge fraction coarse
.01509 and fine .01920 across the entire t≤5 history; this branch is REFINE,
not a continuum-certified amplitude law. The measured floor increase
roughly matches the square of the amplitude ratio at this pair of samples,
but requires a separate small-coupling series with ε=0 and signs.

The physical picture is a single living fluid: primary shear continues
in the same direction, temporarily removing the original high-band
geometry, then rebuilding it with opposite phase; the other two axes
have simultaneous active channels and produce a nonzero floor. More
strongly coupled fields are not captured by a one-coordinate phase model.
The phase observation does not assert that every piece of fluid, every
mode, or every initial condition follows this one simple mechanism.

## CORE 0.41.27 independent completed discovery run

User-provided launch `python3 drnas.py --ns-research discovery --seconds 1800 --out pokusi`
at 75c286f997ada7d74e326901ef9daf2a89413d33 completed EXIT 0 in 125.36 s
(the budget is a ceiling). Internal independent full audit PASS: 31
trajectories/471 sampled nodes, max acceleration error 2.84217e−14.
823 candidate expressions; frozen combined correction passed two of ten
short tests, refuted eight; deployed R0. Causal previous-acceleration slope
correction improved all ten one-step tests only, not a validated free rollout.
Three separate material and moving-selector paths, no measurements reset,
each reached levels 2 and 4 in all controls; strong remains SAMPLED_ONLY,
fine tail and resolution warnings. Independent Cartesian benchmark base
REFUTED, strong/visc REFINE; 48 unit tests PASS. Registry confirms 19 prior 
R³ classes PASS and two UNKNOWN, no new all-frequency continuum certificate.
Full archive SHA-256 211c11aa7d50c9766c1843d315ce971fb5bcebbf74163b2fe5d6feb961746225.
Compact receipt/audit/manifest/registry and all Cartesian summary are
included separately for replay. The full raw archive is retained privately.

### Small-coupling series and exact even symmetry

An independent native full-path amplitude scan, N=18×192×18, dt=.02,
T=2.34, same ν=.0005 and same initial shear, uses actual β sign-crossing
brackets and linear interpolation of measured Z_high in that bracket
(not continued numerical forcing):
| ε | sampled-interpolation phase zero | high Z there | max tail to 2.34 |
|---:|---:|---:|---:|
|0|2.30942048|1.03442e−8|≈0|
|.002|2.30940736|.000573155045|.00024842|
|.004|2.30936802|.002292429646|.00099173|
|−.004|2.30936802|.002292429646|.00099173|
|.008|2.30921076|.009167182713|.00393607|
|.015|2.30868463|.032200708227|.01348347 (REFINE)|
|.015, 24×192×24 |2.30866768|.033239717977|.00362616|

Subtract ε=0, divide by ε²: 143.286, 143.276 and 143.237 for
ε=.002,.004,.008 respectively (same for −.004). At .015 the more
resolved 24×192×24 gives ~147.732, so a universal constant is not
claimed. Coarse .015 at phase zero is slightly lower; stronger
coupling also has higher-order corrections. The ε=0 viscosity-only
baseline is small, not exactly zero. Do not remove it by definition.

There is an exact physical symmetry, not a coincidence of numerical data.
In the rotated orthonormal frame take R=diag(−1,+1,−1), a proper rotation
by π about Y and a shift Y→Y+π. With phase coordinates, define
```
(Tu)(X,Y,Z) = R u(−X,Y+π,−Z).
```
Direct substitution maps the initial u_ε to u_(−ε); pressure transforms as
a scalar, the incompressible NS equations and the positive-viscosity
periodic domain and radial shell projection are invariant. By uniqueness on
a smooth prefix the two paths are related by exactly this transformation.
High enstrophy is therefore even in ε at every common time. For the
leading complex harmonic f_{Z,X}, the transformed f is
−conj(f(Y+π,−Z)), so the sign change of its phase current and the sign
change of cos(Y) cancel; M is unchanged. The measured β observable is also
exactly even. The observed dominant phase crossing is transverse
(β′≈−1.73); where the crossing is unique and smooth in ε, its time is even.
In the finite Galerkin smooth ODE, analytic parameter dependence plus
the implicit-function theorem gives an even expansion of the high
enstrophy at the phase crossing:
```
Z_high(ε,t_cross(ε)) = Z_high(0,t_cross(0)) + C ε² + O(ε⁴).
```
The coefficient C is estimated, not interval-proved. For the continuum,
exact symmetry persists on common smooth unique paths; differentiability
and the crossing condition must be checked before invoking a Taylor law.
This tells us **which physical perturbation family has an even small-coupling
JOJO floor**, not how every field behaves.

Raw data are preserved from the complete native solver, including all
signed stage ledgers used above. Code scripts: tensor_jojo.py,
joint_tensor_jojo.py, phase_jojo.py and phase_sweep.py. Reproduce with
DRNAS_REPO pointing to the native CORE pin as in the previous report.

Half-timestep control at the exact same fine resolution (dt=.01):
phase-zero estimate ε=0: t=2.309420367, Z_high=3.64913e−9;
ε=.002: t=2.309407250, Z_high=.000573145327;
ε=.008: t=2.309210629, Z_high=.009167128800.
Thus the tiny baseline is sensitive to interpolation, but the measured
quadratic floor is stable. This is a finite numerical control, not a
rigorous all-mode interpolation bound.
