# NS-GRAV-10 — local and nonlocal multi-vortex interactions

Continuation of NS-GRAV-09; no new runtime or proof scope. Uses the existing unified CORE symbolic route and a separate NS control. Local spectral experiments were actually executed outside the full installed DRNAS runtime; no NHC receipts yet.

## Model and spatial separation

On the periodic cube [0,2pi]^3, omega=curl(u), S=sym(grad u), p_omega=omega·S omega. Define S_far by the spherical-average Fourier multiplier f(z)=3(sin z-z cos z)/z^3, f(0)=1, z=|k| R. S_near=S-S_far. This is the published spherical Biot–Savart strain split (Buaria et al., Nature Communications 11, 5852, 2020, DOI 10.1038/s41467-020-19530-1). For R<pi it is the periodic spherical split; R=.25,.5,1,2 are chosen diagnostic radii, not universal constants. The exact local enstrophy balance is D_t z=omega·S_near omega+omega·S_far omega+nu Delta z-nu|grad omega|^2, z=|omega|^2/2.

## Actual finite-grid tests

Four unforced incompressible spectral RK4 runs, nu=.01, 2/3 dealiasing, N=32 and 48, dt=.04 and .025, initial energy density E=.125. Taylor–Green to t=6, and six straight smooth periodic vortex tubes to t=4. Two opposite circulation tubes per coordinate axis, transverse centers [(1.1,1.8),(3.6,4.3)] for x, [(1.8,2.2),(4,4.7)] for y, [(2,1.3),(4.6,3.9)] for z, width parameter .42. Each tube has its mean removed and uses periodic von Mises Gaussian-like profile exp[(cos(x-c1)+cos(y-c2)-2)/.42^2]. Initial velocities recovered by periodic Biot–Savart and normalized. Tube labels are initial components only, not individually tracked material structures.

At N48, six-tube t=4: Z=.31898057, P=.07927180, D=.06574646. R=.5 whole-domain near=.00174177, far=.07753003 (97.8% of signed net production). At strongest 1% grid points, near=-.02210414, far=1.18286472, 67.81% points have negative near. N32 corresponding top near=-.02733220, far=1.19357232, negative fraction 64.63%. At N48 t=1,2,3,4 near means of intense subset all negative. For Taylor–Green at t=5, R=.5 strongest 1% near=+2.2693, far=9.2438. So local attenuation is not universal. Changing R can reverse sign; statistical conditioning is essential. Total production agrees with independent spectral calculation within 1.12e-16. Max sampled six-tube enstrophy discrepancy across grids 2.84e-6; pointwise maxima, especially Taylor–Green, are not grid-converged. No empirical validation, new PDE theorem or novelty claim.

## Many-body structure

Write omega=sum_i omega_i and S=sum_j S_j for the six initial labeled tubes. Exactly P=sum_{i,j,l}<omega_i·S_j omega_l>. At t=0, all integrated diagonal-target terms <omega_i·S_j omega_i> vanish to roundoff (max ~3.33e-19); for these straight periodic axis tubes the derivative along the target axis integrates to zero. Mixed target terms account for the nonzero total P=.001674676. Signed contributions of each source strain against total omega: [.001683913,-.000418650,-.001168748,-.001277615,.000282964,.002572811]. Gross absolute sum=.007404700; cancellation 77.38%. This is a cubic many-body decomposition of enstrophy production, not pairwise energy transfer or a material vortex network.

## Global bound and the local open question

Let V_R=4pi R^3/3 and use unnormalized spatial L2 norms. Since S_far is the spherical mean of S, ||S_far||_infty <= V_R^(-1/2)||S||_2 (Frobenius norm). For unforced smooth periodic NS, E_total=integral |u|^2/2 and E_total'=-2nu||S||_2^2. Cauchy–Schwarz gives integral_0^T ||S_far||_infty dt <= sqrt(T E_total(0)/(2nu V_R)). Thus for any fixed R>0 below pi, the time integral of the far contribution to directional stretching is controlled by the energy budget on a finite interval. This does not give a uniform bound as R shrinks. It isolates a local positive-stretching contribution as the remaining difficulty in this decomposition. The local kernel in R3 is proportional to -(n·r)(n·(omega(y)×r))/|r|^5, and vanishes when local and remote vorticity directions are parallel or antiparallel. Its sign is otherwise indefinite. See Constantin & Fefferman (1993), direction of vorticity and regularity, and Hamlington et al., Phys Rev E 77, 026303 (2008).

## CORE test

python3 drnas.py --file research/ns_gravity/interaction_portfolio.json --seconds 100

Expected symbolic controls are zero for parallel directions and for the sum of opposite-source numerators, and opposite signs for the two fixed geometric examples. Do not claim actual CORE PASS until execution. The next research objective is a quantitative bound for the positive local stretching near intense vortices, not an imposed negative sign. Include orientation, spatial separation, Reynolds and R dependence and independent initial conditions. This gives a shared nonlocal-Poisson analogy with gravitational tidal deformation but no equivalence of NS and gravitational singularities.
