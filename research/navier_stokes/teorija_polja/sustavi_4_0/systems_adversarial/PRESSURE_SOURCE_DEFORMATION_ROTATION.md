# Deformation and rotation: two pressure-source branches, one physical force

2027-01-01. CORE 0.42.0, pinned main c30066244f605e28038b96b1e28b2bfc544c2d5d. Uses new native simultaneous Stage/Mesh and its rotational Leray RK4, not a separately imposed dynamics. Same pre-sheared full 3DNS field with physical frequencies sqrt(3),sqrt(2),sqrt(6), ν=.0005, seed phase 4; all three axes and the full zero-mean Poisson pressure. No use of ¾D₃. Physical explanation, not global regularity claim. This is a targeted native-core experiment, **not** a new full 1800-second simultaneous campaign.

## 1. Exact signed split
A=∇u, S=sym A, Ω=skew A, ω=curl u, q=tr(A²)=|S|²−|ω|²/2.
Write q_D=|S|² and q_R=−|ω|²/2. For each branch on the torus remove its own mean and take the same inverse of −Δ. Their means sum to zero (both unsigned means equal Z). On R³ use the common inverse in its natural class, not an arbitrary harmonic field.
```
p_D=(-Δ)^(-1)(q_D-<q_D>), p_R=(-Δ)^(-1)(q_R-<q_R>)
F_D=-∇p_D, F_R=-∇p_R, F_p=F_D+F_R
< F_p⊗F_p > = G_D + G_R + C_DR
C_DR=<F_D⊗F_R+F_R⊗F_D>.
```
These are source contributions, not two physical forces. The same relation holds under any fixed smooth weight W (all eight zones sum to 1). The global power of each gradient against solenoidal u is zero; component powers need not be zero and local powers include flux and internal pressure-strain exchange. The actual pressure power is the signed sum, never the sum of absolute contributions.

Put a=||F_D||₂, b=||F_R||₂, ρ=−<F_D,F_R>/(ab) when both nonzero. Then
```
||F_p||²=(a-b)²+2ab(1−ρ),
η=||F_p||²/(a²+b²).
```
ρ is an opposing correlation of entire spatial vector fields (not the angle of every local vector). This is an objective amplitude-vs-spatial-direction diagnostic; exact tensor preserves off-diagonals and local overlap. No division at zero. Near exact cancellation, small errors in either large branch can change the much smaller resultant.

## 2. Source evolves with physical mechanisms, no independent pressure evolution
For L=D_t−νΔ, P=ω·Sω, H=∇²p and finite Galerkin momentum residual r:
```
L q_D = −2 tr(S³) − P/2 −2 S:H −2ν Σ_l |∂_l S|² +2 S:sym∇r
L q_R = −P +ν Σ_l |∂_l ω|² −ω·curl r .
```
These are pointwise exact on a smooth path from the strain and vorticity equations; verify tr(S Ω²)=P/4. The pressure and projection terms retain their sign. Their sum gives Lq, with the combined P coefficient −3/2. No hidden or repeated reserve dissipation. Pressure is instantaneous Poisson response; material force-jerk components use
```
J_D = −∇ ∂_t p_D + (u·∇)F_D
J_R = −∇ ∂_t p_R + (u·∇)F_R
D_t F_p = J_D+J_R.
```
The material derivative is not interchangeable with inverse Laplacian: ∂_t p_i is obtained from actual ∂_t q_i, then advection of the resulting force is added. Exact padded source and pointwise material-jerk reconstruction. Jerk covariance quadrature is sampled; its cubic products need a still larger grid for exact spectral integration of their square, so the jerk norms are numerical diagnostics.

## 3. Native experiment, same actual path
| grid, dt | t=0 total RMS | t=2.06 total RMS | t=4.68 total RMS | η at t=4.68 |
|---|---:|---:|---:|---:|
|12×128×12,.02|.004614385|.006172750|.049989229|.000922175|
|12×128×12,.01|.004614385|.006172751|.049989321|.000922179|
|18×192×18,.02|.004614385|.006549687|.014302175|.0000754466|
|24×256×24,.02|.004614385|.006558880|.013124865|.0000635762|

Finest sampled states:
| t | RMS deformation contribution | RMS rotation contribution | total RMS | opposing correlation | dominant covariant axes D/R/total |
|---:|---:|---:|---:|---:|---|
|0|1.1931270|1.1931270|.00461438|.999992521|Y/Y/Y|
|1.52|.3068152|.3068318|.00418881|.999906810|Y/Y/X|
|2.06|.2050688|.2051299|.00655888|.999488715|X/X/X|
|2.32|.1937984|.1938758|.00724303|.999301950|X/X/X|
|3.88|.6291066|.6291190|.00843908|.999910029|Y/Y/Z|
|4.68|1.1639270|1.1639643|.01312486|.999936424|Y/Y/Y|

At 4.68 on finest, relative contribution of norm mismatch (a-b)² to total force norm² is 8.0862e−6, spatial field decorrelation accounts for 0.999991914. At 2.06 mismatch ratio 8.68996e−5. This identifies the source of the small resultant within this case **not** a universal pressure constraint. At t=1.52 and t=3.88 both branch leading axes are Y yet the resultant leading axes X and Z respectively. At 4.68 global η=.0000635762, local eight η range .0000634446–.0000637408. Pressure signed resultant power at 4.68 on finest (+2.4050e−6,+1.40945e−5,−1.64995e−5); the axes are the fixed oblique physical frame, not arbitrary independently rotated branch frames.
At t=4.68, finest jerk RMS D=.798355, R=.798498, total .032009. The discrepancy at recross on coarse grid is spatial, not timestep: the smaller resultant is sensitive, even when both large branches are closely converged. The earlier force-vector REFINE is retained.

Eight sampled nodes per control, independent base/half-step/fine/refined. Across all six runs: direct source residual ≤2.26e−14, pointwise force closure ≤2.92e−15, material-jerk reconstruction ≤3.77e−15, material source PDE error ≤9.01e−13, eight-zone total-tensor partition error ≤4.88e−19. These are floating-point identities/diagnostics not continuum convergence proofs. Finest pressure magnitude at recross remains REFINE.

## 4. Exact opposing and reinforcing tests
The zero-coupling ε=0 pre-shear has u_X(Y,t), u_Z(X,Y,t), u_Y=0: triangular A and tr A²=0 **pointwise**, yet |S|²=|ω|²/2 individually nonzero. The invariant periodic class evolves by heat in u_X and advection-diffusion in u_Z; no actual pressure force even while high-band enstrophy unthreads and rethreads. In numerical full native RK4 the two branches continue to cancel to roundoff, total RMS at 4.68 3.389e−16. This is a control with a particular physical symmetry, not a statement that all JOJO is pressure free.
At ε=.008, fine grid, initial total force .01845754 (exactly four times weak initial by observed symmetry/form), at t=2.06 .02616939 (approximately fourfold), at t=4.68 .06468224 (not fourfold). The actual stronger case includes nonlinear interactions and is not assumed to be a rescaling. No universal amplitude law or all-axes pointwise alignment asserted.

Exact rational Fourier fixture on the user's full 3D starter u=(sin y,sin z,sin x−cos x sin y):
q=−2 cos x cos y cos z. Shell entries are (D norm², R norm², signed cross, total norm²):
| shell k² | D | R | cross | total |
|---:|---:|---:|---:|---:|
|3|1/24|1/24|+1/12|1/6|
|4|3/128|3/128|−3/64|0|
|5|1/80|1/80|−1/40|0|
|8|1/512|1/512|−1/256|0|
Exact Gaussian-rational convolution, no truncation. Same two branches reinforce at one shell and annihilate at three others. Thus source intensity alone cannot determine a physical pressure direction.

## 5. R³ caution: preserve combined source before large-distance interpretation
For smooth divergence-free sufficiently decaying fields, q=∂ij(u_i u_j) exactly. If u∈L², the Fourier identity gives |F̂_p(k)| ≤ C|k| ||u||₂² (depending only on transform normalization), whereas q_D/q_R individually may carry equal/opposite nonzero integrals under finite enstrophy. The branch monopoles cancel in the recombined source. A branch-only far field is not a physical pressure force; finite energy alone does not quantify all pointwise tails. This is a low-frequency compatibility constraint, not all-data regularity.

Raw data: six experiments and exact fixture in the replay archive. Reproduce in a checkout of the pinned native CORE with DRNAS_REPO pointing to its root; the script imports new simultaneous Mesh/Stage. Source diagnostics are snapshots on a single native full path, not separate forced solutions for each branch.
