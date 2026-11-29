# NS-GRAV-13 — pressure feedback on the vortex network

Status: exact analytical/local symbolic counterexample and finite-grid numerical diagnostics, not a global regularity proof or a new physical law. Existing unified CORE portfolio, no new runtime or NHC claim type.

## Exact identities

Unforced smooth incompressible NS on the 2pi periodic torus with nu>0 and density-normalized pressure. A=grad u, S=(A+A^T)/2, Omega=(A-A^T)/2, H=Hess p, xi=omega/|omega| at nonzero vorticity, alpha=xi^T S xi. Then Delta p=-tr(A^2)=|omega|^2/2-||S||_F^2 and D_t S=-S^2-Omega^2-H+nu Delta S. Since Omega omega=0,

D_t alpha=-alpha^2+|S xi-alpha xi|^2-xi^T H xi+nu[xi^T Delta S xi+2(S xi-alpha xi)·Delta omega/|omega|].

Also D_t(S omega)=-H omega+nu[(Delta S)omega+S Delta omega]. The quadratic terms cancel in this vector identity. See Buaria & Pumir (2023), JFM 973 A23, doi:10.1017/jfm.2023.786; Yang et al. (2024), JFM 983 R2, doi:10.1017/jfm.2024.143. These identities and the nonlocal pressure feedback are established mechanisms.

For pair geometry as in NS-GRAV-12, with q=xi_X·xi_Y and bisectors e+,e-, the explicitly pressure-dependent part of the material derivative of Gamma is
G_p=e-^T Hbar e- - e+^T Hbar e+, Hbar=(H_X+H_Y)/2.
The pressure contribution to q'' through D_t S is
J_p=-m·(I-nn^T)H_X n - n·(I-mm^T)H_Y m
=(1-q^2)G_p+q sqrt(1-q^2)e+^T(H_X-H_Y)e-.
Both are unchanged by adding independent isotropic scalar matrices to H_X,H_Y. They are NOT the total derivatives; moving directions, strain mismatch, viscosity and other terms must also be included.

## Exact same-local-jets counterexample

For epsilon=+1 or -1 use
u=(sin z+epsilon h(y), sin x, 2 sin y),
h(y)=5 sin y-4 sin(2y)+sin(3y).
The fields are smooth periodic divergence-free and their velocity derivatives of all orders 0 through 4 agree everywhere on y=0 since h^(j)(0)=0 for j<=4. Both have mean kinetic energy 12 and identical modal energies (sign-changed components are orthogonal to the other component at the same wavevector). Their zero-mean pressure is
p=epsilon cos x [5 cos y-(16/5)cos(2y)+(3/5)cos(3y)].
Direct differentiation gives Delta p=-tr(A^2). At the origin omega=(2,1,1), alpha=1, H=diag(-12epsilon/5,12epsilon/5,0). The turning term is 1/2, pressure term 6epsilon/5 and viscous term -nu. D_t alpha=6epsilon/5-nu-1/2. At nu=1/100 the two derivatives are 69/100 and -171/100. Same local jets, same energy, opposite stretching acceleration solely due to pressure. This is an initial-time counterexample, not a claim about the global solution.

For X=(0,0,0), Y=(0,0,pi/2), n=(2,1,1)/sqrt(6), m=(2,0,1)/sqrt(5). The same local jets and pair orientation q=sqrt(30)/6 hold for both fields, but J_p=3 sqrt(30) epsilon/25 and G_p=18 sqrt(30) epsilon/25. Pressure can push the pair-angle acceleration in either direction. This is the explicit pressure contribution, not necessarily the sign of the total q''. All these results were evaluated exactly with SymPy locally; no registered NHC receipt for the PDE.

## Actual four resolved-field simulations

Repeat the NS-GRAV-12 Taylor–Green and six-tube initial conditions, nu=.01, 32^3 dt=.04 and 48^3 dt=.025, 2/3 dealiasing, RK4, integer-time snapshots, TG to t=6, tubes to t=4. Recover resolved pressure independently from -tr(A^2) and -k_i k_j FFT(u_i u_j)/|k|^2, with the same cutoff. Max relative Fourier pressure residual <7.3e-16, projected Poisson residual <5.4e-15, alpha identity residual <1.2e-15 and J_p identity residual <2.1e-15. These compare algebraic representations, not discretization errors.

Mean pressure contribution -xi^T H xi in strongest 1% grid points:
time | TG32 | TG48 | tubes32 | tubes48
0 | -.42341 | -.42928 | -.53679 | -.54153
1 | -.18442 | -.18326 | -.19167 | -.18777
2 | +.28814 | +.29974 | -.09888 | -.10132
3 | +.24085 | +.31880 | -.04707 | -.04300
4 | +.25675 | +.35175 | -.02225 | -.02278
5 | +.23730 | +.32728 | n/a | n/a
6 | +.14945 | -.02435 | n/a | n/a

Thus pressure is not sign-definite, and the late TG sign is not resolution-converged. At t=4 six-tube N48 the isotropic contribution is -.96920 and trace-free contribution +.94642; most of the opposing contributions cancel. At t=4 TG N48 the corresponding values are -1.00965 and +1.36140. The isotropic part does not enter G_p or J_p.

70523 correlated pair samples (same selection as NS-GRAV-12: strongest 1% targets, strongest 10% sources, six directions at distance pi/8, exclude near-degenerate q). G_p>0 for 99.64%, 97.35%, 95.30%, 95.18% in TG32, TG48, tubes32, tubes48 respectively. A positive G_p favors the increase of the bisector strain gap, NOT guaranteed pair alignment; mismatch and other contributions matter. These are instantaneous resolved-field diagnostics, not independently sampled trajectories. Numerical results are not empirical validation or a continuum proof.

## Exact global-pressure analogy and the obstacle

Writing p_hat(k)=-k_i k_j (u_i u_j)_hat/|k|^2, normalized Fourier coefficients imply |p_hat(k)|<=<|u|^2>=2E_mean. For smooth Gaussian-filtered pressure Hessian H_R with multiplier exp(-R^2|k|^2), obtain ||H_R||_infty<=2E_mean(0) sum_{k != 0}|k|^2 exp(-R^2|k|^2) for any fixed R>0. The sum converges (scales like R^-5 at small R). This controls a low-pass component, not a literal outside-radius component, and deteriorates as R->0. The uncontrolled residual and its directional sign remain the hard part. The gravitational analogy is the elliptic Hessian of a potential; gravity's source is density whereas pressure's source is indefinite and quadratic in gradients. Do not equate the two.

## Unified CORE and follow-up

python3 research/ns_gravity/audit_pressure_feedback.py
python3 drnas.py --file research/ns_gravity/pressure_feedback_portfolio.json --seconds 220

The portfolio checks the symbolic contractions, a rational sign box and a counterexample box with existing registered reasoning, and attempts two exact scoped Fourier NS initial-data routes. UNKNOWN is an acceptable research outcome. Full new integrated runtime/NHC results are not yet observed. Local simulations and exact audit actually executed outside the installed runtime. Next: derive a signed estimate for trace-free pressure feedback combined with local Biot–Savart stretching and orientation dynamics; require closure without a hidden regularity assumption. No claim of novelty before literature review.
