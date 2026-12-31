# PHYSICS FIRST — why whole-fluid vorticity gradients sharpen: two geometric effects and one exact redistribution

31.12.2026. Follow-up to [common preturn sequence](PHYSICS_FIRST_COMMON_PRETURN_SEQUENCE_AND_SCALE_MECHANISM.md). Frane's priority: understand mechanisms on the same real fluid, no new weighted regularity arguments. Re-read existing saved full periodic spectral fields; no new evolution/simulation. Whole-space formulas also valid for sufficiently smooth decaying full R³. 

## 1. One exact pointwise chain

Let A=∇u, S=sym A, ω=curl u, B=∇ω with \(B_{ij}=\partial_j\omega_i\), and \(J_{ij}=(\partial_jS_{ik})\omega_k\). Then
\[
 (D_t-\nu\Delta)B=SB-BA+J.
\]
At every point
\[
 \tfrac12(D_t-\nu\Delta)|B|²=
 S:BB^T-S:B^TB+B:J-\nu|\nabla B|².
\]
The two first terms are distinct physical effects: stretching of the vorticity-gradient components (left multiplication) and deformation of their spatial directions (right multiplication). A's skew part drops from \(\mathrm{tr}(B^TB A)\). This does not isolate a fluid cell from its neighbors; A and ω are the full solution.

## 2. NEW exact cancellation: variation of stretching is globally an exchange, not direct creation of palinstrophy

At fixed point, \(B:J=\sum_j(\partial_j\omega)^T(\partial_j S)\omega\) can be positive or negative. Let c=curl ω. \(\Delta S=-\operatorname{sym}\nabla c\) follows from \(\Delta u=-\mathrm{curl}\,\omega\). Then
\[
 \int B:J=-\tfrac12\int\omega^T\Delta S\omega
 =-\tfrac12\int c\cdot(\omega\cdot\nabla)\omega=0.
\]
Indeed div ω=div c=0 and \((\omega·∇)\omega=\nabla(|\omega|²/2)-\omega\times c\); dot with c leaves a divergence. The exact local flux is
\[
 B:J=\tfrac12\nabla\cdot\left[V+\omega(\omega\cdot c)-\tfrac12|\omega|²c\right],
 \qquad V_j=\omega^T(\partial_j S)\omega .
\]
Thus, for smooth moving spatial zones, keep the full boundary flux of this expression, ordinary advection and diffusion; for the whole field they disappear. No claim local term small or zero. This also does not isolate the future dynamics of J, which feeds B itself.

For \(N=\|\nabla\omega\|_2²\), \(M=\|\Delta\omega\|_2²\),
\[
 \boxed{N'=2\int S:(BB^T-B^TB)-2\nu M.}
\]
The entire nonlinear global production of vorticity gradients comes from the difference between two real geometric effects, not the third direct heterogeneity term. Together with \(X=\|\omega\|²,\ F=\int \omega^TS\omega,\ X'=2F-2\nu N,\ k_\omega²=N/X\),
\[
 (k_\omega²)'=\frac2X\left[\int S:(BB^T-B^TB)-k_\omega²F\right]
 -2\nu\left(M/X-k_\omega^4\right).
\]
The latter compares actual gradient creation with increase of vortical intensity and scale-selective diffusion; viscosity alone cannot sharpen this characteristic scale. No new weights or theorem of regularity.

## 3. Geometry the user can picture

Write actual singular-axis decomposition \(B=\sum_\ell\sigma_\ell a_\ell b_\ell^T\). The direction a is the orientation of the vorticity component change; b is the spatial direction across which it changes. Then
\[
 S:(BB^T-B^TB)=\sum_\ell\sigma_\ell²
 (a_\ell^T S a_\ell-b_\ell^T S b_\ell).
\]
When a lies along stretch and b along compression, both signs cooperate: the difference of vorticity grows while the spatial separation shrinks. When those roles reverse, gradient production can be negative. If component and spatial Gram tensors coincide, these effects cancel locally. In particular S:C with \(C=BB^T-B^TB\) is the relevant geometric mismatch; C symmetric and trace-free, not a normative control functional. The σ axes need not be individual material lines or distinct when singular values coincide; tensor formula remains valid.

How pressure enters this event: \(D_t S=-S²-\Omega²-H_p+\nu\Delta S\), so the explicit pressure Hessian term in the material change of S:C is exactly \(-H_p:C\). Its isotropic trace part does no work against trace-free C; only anisotropic pressure curvature changes this direct correlation. B evolves through same S,A,J and diffusion, so indirect pressure effects remain and cannot be dropped. This connects the earlier odd/even pressure picture to actual gradient geometry: odd force changes momentum; even anisotropic Hessian changes the strain that operates on this mismatch. No universal sign or event timing implied. 

## 4. Verified on the existing full fields, no new simulations

Re-read binary Fourier records in old DRNAS Record Lab directories (documented normalized forward FFT, Galerkin cube 3K<N, components u,v,w,p). Reconstruct actual real field, calculate A,S,ω,B from spectral derivatives, retain exact source mean convention. [Reproducer](physics_gradient_geometry/analyze.py), [all 16 snapshot rows](physics_gradient_geometry/results.json). Compute T1=B:J, T2=S:BBᵀ, T3=−S:BᵀB; compare N′ both via these terms and from direct Galerkin RHS \(u_t=-ΠP_K(u·∇u)+νΔu\) at same snapshot (no time step). Cubic sums obey 3K<N and derivative pairing with band-limited B makes projection appropriate. Discrete normalization spatial averages. Results:
- max |X−saved X|=1.23e−13; max |N′−direct|=1.42e−14; max discrepancy between T1 and integration-by-parts form 2.02e−16; all global T1 absolute ≤2.5e−16.
- N32, N32half, N64 shear (same actual initial data, ν=.004); tg32 and tg48 (same Taylor, ν=.02). Different resolutions not separate independent fluids. N64/shear later growth still open at t4, not a measured peak; Taylor fields only beginning and t12, not full snapshots at t1.4–2.7. Thus cannot identify earlier Taylor precursor T-term without additional saved fields.

| Existing state | t | T2 component-stretch | T3 spatial-distortion | k²' nonlinear | k²' diffusion | k²' total |
|---|---:|---:|---:|---:|---:|---:|
| shear64 first doubling | 2.071995 | 2.76215 | 2.27825 | 3.08789 | −.09925 | +2.98864 |
| shear64 second doubling | 3.744810 | 15.63067 | 17.09307 | 10.49598 | −2.35575 | +8.14023 |
| shear64 end | 4 | 19.82396 | 22.47763 | 12.67054 | −3.40733 | +9.26321 |
| shear32half end | 4 | 17.3414 | 18.6437 | 10.1688 | −2.03498 | +8.13382 |
| Taylor48 end | 12 | .096478 | .059087 | 2.05461 | −2.69467 | −.640061 |
| Taylor32 end | 12 | .096292 | .058912 | 2.04621 | −2.68366 | −.637448 |

Shear actual acceleration of structure sharpening is joint: the spatial distortion term rises past component stretching by second record; both positive. Time-halving at N32 changes little, N32→N64 quantitative differences at second record are substantial (not converged), signs stable. In the late Taylor example both nonlinear contributions remain positive, yet diffusion makes characteristic inverse scale decline. This is how different event timelines can arise under identical laws. A positive strain-production contribution does not imply a growing global vortensity or scale. No new simulation, no universal sign extrapolation from snapshots.

To reproduce on existing saved dataset: run Python analyze.py /path/to/shift-feedback; JSON generated in physics_gradient_geometry under working cwd. Raw spectral fields were already preserved on Dot's cloud, not included in this commit. No invented checkpoint or inferred missing inter-frame field. 

## Next physical layer

Follow how the actual tensor C and its alignment with S evolve **before** the ratio/rate precursor, with full anisotropic Hessian and boundary transfers at the same times. The exact cancellation above removes one supposed global direct source but not its local exchange or indirect influence. Do not equate state-space equality at two points with identical history. Goal is understanding of cause, not a new regularity bound.
