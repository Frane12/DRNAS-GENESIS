# One living 3D fluid: Newton, isotropic pressure stress, unsteady Bernoulli, force interaction

2027-01-01. Following main 3ecede26, physical explanation first, not an
all-data regularity claim. Unforced periodic incompressible full native
3DNS, ν=.0005, ε=.002, same pre-sheared initial condition as the objective
JOJO report. All vectors are expressed in the same three orthonormal oblique
physical coordinates. No reset, assumed future trajectory, prescribed force,
or ¾D₃ expenditure. Full pressure computed from the padded Poisson source;
mean pressure fixed to zero. A spatially varying isotropic pressure stress
is not a spatially constant force. Bernoulli is not assumed conserved for
unsteady viscous rotational flow.

## 1. Newton and Bernoulli on the same material particles

Let A=∇u, a=D_t u, F_p=−∇p, F_ν=νΔu. In a finite Galerkin replay keep
the actual omitted-mode momentum residual r:
```
u_t = R
a = R + A u = F_p + F_ν + r .
d X/dt = u(X,t)
d u(X,t)/dt = F_p(X,t)+F_ν(X,t)+r(X,t)
d(u_i²/2)(X,t)/dt = u_i (F_p,i+F_ν,i+r_i).
B=p+|u|²/2
D_t B = p_t + u·F_ν + u·r .
−Δp_t = 2 tr(A ∇R).
```
Transport Au is not an extra body force. Pressure cancels from the last
material B law only after the kinetic pressure work and u·∇p are combined
with opposite signs. The time pressure, viscous work, and residual remain.
The pressure Poisson source and its derivative use all velocity-gradient
components on padding with support strictly larger than 4K. Integrate
16 fixed material labels by exact Fourier interpolation and RK4 using the
same intermediate states. Integrate signed impulse, component power and B
rate at every RK stage. No moving-selector replacement.

| grid, dt | maximum absolute Newton component storage closure | work closure | B closure |
|---|---:|---:|---:|
|12×128×12,.02|9.850e−8|6.601e−8|6.570e−8|
|12×128×12,.01|5.951e−9|3.978e−9|3.835e−9|
|18×192×18,.02|3.284e−7|1.807e−7|1.924e−7|

The closure describes the numerical integrals on each trajectory, not
spatial convergence. On base label 0 from 0 to 4.68 actual Δu =
(−.02031994,+.02391615,−.03698994), pressure impulse
(−.01820413,+.02131136,−.01021100), viscous impulse
(−.00148603,−.00015483,−.02839518), projection impulse
(−.00062979,+.00275962,+.00161625).
Unsteady B terms (p_t,viscous work,residual work) =
(−.01081216,−.02788986,+.00136311), actual ΔB=−.03733891.
The material path itself changes with resolution: on fine label 0 Δu =
(−.01462760,+.00231115,−.02796123), ΔB=−.03516544. These are not
the same physical limit to high accuracy; do not hide that uncertainty.

## 2. Global and local vector-force tensor

Define F=F_p+F_ν (exclude r from continuum physical force; report it as
separate finite-projection defect), and covariance tensors
Q_p=<F_p⊗F_p>, Q_ν=<F_ν⊗F_ν>, C=<F_p⊗F_ν+F_ν⊗F_p>.
Then <F⊗F>=Q_p+Q_ν+C. These matrices are measured on the same state and
their signed mixed entries are not extra force sources. At global level
< F_p·F_ν >=0 by ∇·Δu=0. This is orthogonality of scalar L² inner product,
**not** pointwise orthogonality and not C=0.

For local smooth weight W (the same eight partition weights used earlier),
exactly:
```
<F_p·F_ν W> = <p F_ν·∇W>
< W u_i F_p,i > = <p u_i ∂_i W> + <W p ∂_i u_i>
< W u_i F_ν,i > = (ν/2)<ΔW u_i²> − ν<W |∇u_i|²>.
< W F_p > = <p∇W>, < W F_ν > = −ν<∇u ∇W>.
```
Boundary flux is a finite smooth-mask flux, not an artificial independent
source. Pressure internal exchanges cancel only after all three axes
are summed. Weighted material/Eulerian B balance:
d<W B>/dt=<B(W_t+u·∇W)>+<W(p_t+u·F_ν+u·r)>.
These identities express Newton's momentum and kinetic power in an
incompressible fluid without falsely assuming a conserved Bernoulli quantity.

A direct tensor identity produces the observed cross-force tensor:
```
q = tr(A²) = |S|²−|ω|²/2,       −Δp=q
C = ν< p(∂_i Δu_j+∂_j Δu_i) > = 2ν<p ΔS> = −2ν<q S>.
```
Here C denotes the FULL symmetric sum (no half). Trace=0 from tr S=0.
For the same W,
```
C_W = −2ν<W q S>
      +4ν<S(∇W·∇p)> + 2ν<p S ΔW>
      + <p(∇W⊗F_ν + F_ν⊗∇W)> .
```
Trace of bulk and the first two W corrections is identically zero;
trace of the last boundary tensor reproduces 2<p F_ν·∇W>.
All off-diagonals retained. At each Fourier coefficient,
F_ν(k)=−ν|k|²u(k), so C(k)=−ν|k|² times the FULL symmetric
pressure-work tensor F_p(k)⊗conj(u(k))+u(k)⊗conj(F_p(k)) (take real
part). This is a joint physical identity, not two independent energetic
costs. When summed over many frequencies, signs need not in general be
opposite, but the measured example has that sign pattern.

Audit on 8 base checkpoints, 5 refined checkpoints, and additional
4+4 independent base/fine tensor checks: local pressure flux, viscous work,
pressure-viscosity cross flux, and weighted Bernoulli balance all close
in floating point. Full C_W analytic reconstruction error ≤2.04e−20
in the base, ≤4.24e−21 fine. Vector force flux errors ≤2.17e−19.
At 4.68 base max local trace −1.54587931e−6 is entirely reconstructed
by boundary term, bulk trace 0. Fine local example +1.98401556e−7 is
also entirely boundary, bulk trace 2.65e−23. Local selection and magnitudes
are resolution-sensitive; the algebraic identities are exact.

## 3. Simultaneous force directions and spatial control

Same full path, t=4.68 (scalar high recovery). Force work signs +,+,−
and C diagonal signs −,−,+ persist. Absolute force magnitudes are
sensitive to spatial resolution even though ordinary high-band storage
already appears stable.
| resolution | RMS pressure | RMS viscous | norm C | dominant axes of Q_p / Q_ν / force Q |
|---|---:|---:|---:|---|
|12×128×12,.02|.04998923|.00817293|2.12184e−5|Y/Z/Y|
|12×128×12,.01|.04998932|.00817293|2.12184e−5|Y/Z/Y|
|18×192×18,.02|.01430217|.00818508|1.76862e−6|Y/Z/Z|
|24×256×24,.02|.01312486|.00819895|1.14014e−6|Y/Z/Z|

At t=2.06, pressure rms .00617275, .00654969, .00655888 on successive
spatial grids. At 4.68 refined signed pressure power
(+.00000240502,+.00001409450,−.00001649951); sum vanishes. At initial,
trough and recovery, **pressure covariance principal axis** Y→X→Y on
all resolutions, viscous covariance Z at these checkpoints, total covariance
Z→X→Z on 18/24 rather than the coarse Z→X→Y. These are principal
directions of aggregate force tensors, not a single arrow shared by
all particles. Force and pressure cross quantities are REFINE in
magnitude at recross; robust sign and pressure orientation do not certify
the other details. At t=4.68 refined global rms residual ≈.00138968,
base .00283246, and labels can have non-negligible residual; never
delete projection errors just because global energy work vanishes.

## 4. Material jerk, not an independently added source

With R_t=−P_M Π[(R·∇)u+(u·∇)R]+νΔR, exact same Galerkin tangent:
```
J_p = D_t F_p = −∇p_t − H_p u
J_ν = νΔR + (u·∇)(νΔu)
J_r = ∂_t r+(u·∇)r
J_a = D_t a = R_t + (∇R)u + A R + (u·∇)a
     = J_p+J_ν+J_r .
```
Each derivative evaluated from the actual full instantaneous field.
Padded pointwise identity error ≤8.14e−16; weighted unsteady
Bernoulli derivative residual ≤3.32e−17. Jerk covariance quadrature
is sampled (degree-three jerk products may need still more padding
for exact spectral integration of their square); not used as a proof.
At initial/t=2.06/t=4.68 refined pressure-jerk RMS approximately
.009991/.009923/.032009, viscous-jerk RMS .006205/.001070/.005903.
Thus force vectors and their changes have distinct simultaneous
directions and scales; neither scalar pressure work nor scalar enstrophy
alone describes this physics.

The original illustration uses the 12×128×12 .02 run, so read its
force magnitudes as that discretization, not converged values. The code
and selected data retain the physical axes and cross terms and the
refined checkpoints. No result claims all-data regularity.

Scripts: force_vectors.py, force_flux_jerk.py, plot_force_jojo.py.
Raw archives retained privately; compact selected replay includes all nine
zone records at key nodes, including the full force and jerk tensors,
and fixed material labels. Reproduce with DRNAS_REPO pointing to the
native CORE pin in the preceding report.
