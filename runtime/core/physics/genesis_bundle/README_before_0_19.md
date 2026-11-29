# DRNAS GENESIS 0.17.0

Nova kumulativna nadogradnja: vidi README_0_17.md.

# GENESIS 0.14 — controlled conversion of linearized scalar waves

Continuation of the exact selected model from GENESIS 0.13. This is a normalized, classical, linear perturbation experiment, not a demonstration in matter or a new physical law. The previous release is included unmodified in `DRNAS_GENESIS_0_13/`. The new experiment has not been integrated into the native CORE or GitHub.

## Reproduce

Install Python, NumPy, SymPy, SciPy (`requirements.txt` in 0.13 plus SciPy; tested NumPy 2.3.5, SymPy 1.14.0, SciPy 1.17.0). From the extracted root:

```
OPENBLAS_NUM_THREADS=1 python wave_transfer.py > wave_results.json
OPENBLAS_NUM_THREADS=1 python bandwidth.py > bandwidth_results.json
```

## Model and limitations

Use c=1 and central spatial wavenumber k=2*pi (wavelength=1). The background is spatially homogeneous with field velocities sqrt(S)*(cos theta,sin theta), so all backgrounds remain within the certified Euclidean gradient norm ball of 0.13. A time-dependent homogeneous background of this type is kinematically integrable but generally requires external sources. One can realize the prescribed trajectory in the equations of motion by adding sources linear in the fields; they do not add quadratic perturbation terms. No physical implementation or energy cost of the entire source/background system is provided. This is a temporal modulation, not scattering through a stationary spatial interface, and not electromagnetic or gravitational wave conversion.

The quadratic perturbation Lagrangian for one Fourier mode is (qdot^dagger K qdot - k^2 q^dagger G q)/2, where P=n*n^T, F=S/2+a*C(S), w=g^4, K=2F' I+4S F'' P, G=2F' I-2a S w (I-P). The canonical equations are qdot=K^-1 p, pdot=-k^2 G q. K and G were cross-checked against the original full gradient Hessian on 72 backgrounds. The exact return surfaces have K=G=2F'I, so changing theta there cannot convert modes. Fixed theta also leaves the two field components uncoupled in a basis aligned with the background. Coupling of the lab-field components occurs for rotated anisotropic backgrounds. It is mathematically akin to phase retardation in birefringence; do not claim novelty.

Initial S=1/8, final S=15/16, theta=0 at both ends. The incoming complex Fourier mode has unit positive quadratic energy in phi. Four raised-cosine ramps of duration 16 each: raise S to the plateau (theta=0), rotate theta, hold, rotate back, raise S to final. All S values traversed are in the certified ball. Hold propagators are exact constant-coefficient oscillator matrices; ramps are DOP853. At the endpoints K,G are diagonal, so field energies are unambiguously assigned. During rotation cross terms need not vanish, so we do not attribute instantaneous bare-field energies there. The plotted hold-duration curve represents a family of completed runs, not the instantaneous trajectory of one wave.

The finite author-defined grammar scans 8 plateau S values (3/8 through 13/16, including 9/16), each at theta=45 degrees with 401 hold durations from zero to twice the ideal half-beat time; three further angles tested at 9/16; fixed theta and exact root rotation controls. Select the plateau with earliest sampled >=99% output fraction; then select its best sampled hold. This is not global optimization and not independently discovered by an autonomous general engine.

Selected S=3/4, hold 107.9340683897 central wavelength/c units, total time 171.9340683897. Output E_phi=0.00006378439193, E_chi=1.00082860458441, fraction 0.9999362724778063. For fixed orientation and rotating at exact root conversion is zero up to roundoff. The energy balance follows dE/dt=(-qdot^dagger Kdot qdot + k^2 q^dagger Gdot q)/2. Integrated external work on perturbations =0.000892388989777; E_out=1.000892388976339, residual=-1.34e-11. No gain without source work. This is net work on the perturbation only, not total input cost or device efficiency. Tighter tolerance repeats the result; no independent physical validation or proof of general conversion efficiency.

Bandwidth: a first serial computation timed out and was replaced by a vectorized direct integration of 121 independent Fourier components, k/k0 in [0.4,1.6]. The same profile is used for all frequencies, without per-frequency tuning; Gaussian incoming spectral-energy weights are normalized on this finite interval. Approximate output fraction at relative RMS widths 1%, 5%, 10%, 20%: 99.9692%, 99.3870%, 97.6109%, 91.2963%. These are discrete synthetic spectral tests, not measured pulse transmission or continuum convergence. The center reproduces the single-mode simulation. No nonlinear backreaction, losses, noise, or source overhead considered.

## Research registry

G014-U01: bounded driven-wave conversion candidate, numerical only. Next: source-free/integrable spacetime backgrounds, actual spatial scattering, nonlinear backreaction and source energy budget, physical scales and comparison to known coupled-mode systems. G013-U01 remains the input model; no claim of a new phenomenon.

## Aktualna verzija 0.18.0

Vidi [README_0_18.md](README_0_18.md) za kauzalnu memoriju i reprodukciju.
