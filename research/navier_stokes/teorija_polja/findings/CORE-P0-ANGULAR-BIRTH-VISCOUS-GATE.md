# P0 — spontaneous angular complement birth and angular viscous gate
2026-12-16. Continuation of 6d47a367a79eee410575bf226026a697b1e79221 on the separate OpenAI audit branch. Smooth finite-energy unforced R3 solution, nu>0. No bibliographic novelty claim; no full DNS or native NEMESIS run in this step. The previous angular sum-free identity does not imply invariance of the shell.

## Exact dynamical adverse control, actual local NS solution
Use psi=(x²-y²) exp(-q), q=x²+y²+z², u0=(dy psi,-dx psi,0). This Schwartz divergence-free field has only rotation-character modes ±2, for the unitary vector rotation action of the parent. In cylindrical coordinates psi=r² exp(-q) cos(2theta), omega_z=4(3-r²) psi, and curl((u0.grad)u0)_z=u0.grad omega_z=8 r^4 exp(-2q) sin(4theta). Thus the Leray projected quadratic term has nonzero complementary mode; pressure cannot remove its curl. Let A=P_{2<=|m|<4}, a=Au, b=(I-A)u. Because b(0)=0, viscosity has no complement at t=0 and b'(0)=-P_Leray B(u0,u0); B has only modes 0,±4. For the actual smooth local solution, b(t)=t b'(0)+o(t) in H1. Use ||grad P_Leray B||2²=||curl B||2². Exact symbolic Gaussian integration on R3 gives E0=3 sqrt(2) pi^(3/2)/16, Y0=27 sqrt(2) pi^(3/2)/8, X0=297 sqrt(2) pi^(3/2)/8, ||curl B||2²=285 pi^(3/2)/256. Therefore eta(t)=Y_b/Y=(95 sqrt(2)/576)t²+o(t²)>0 for sufficiently small t>0. Initial centered radial variance sigma=1-Y0²/(2E0 X0)=2/11. This is a true short-time dynamical obstruction to invariant angular purity, not a blowup or scalar budget fixture.

For prescribed positive spatial cutoff 2K, replace u0 by P_{>=2K}u0; projections commute with rotations. As K→0 these data converge in H^s for every finite s, and the complementary high projected quadratic term converges in H1 to the nonzero term above. For any fixed K>0 scale the original data by u_lambda(x)=lambda u0(lambda x) and use relative cutoff 2K/lambda sufficiently small. Thus birth also occurs in the P0 high-spatial shell for some data for any fixed K. The displayed numerical coefficient is for K=0, not asserted at arbitrary cutoff.
Under exact NS scaling U_lambda(x,t)=lambda U(lambda x,lambda²t), E_lambda=lambda^-1 E, eta_lambda(t)=eta(lambda²t) at zero spatial cut. The initial eta'' scales lambda^4, despite decreasing initial energy. No uniform physical-time bound on eta'' in terms of energy upper bound and nu alone. Does not preclude a same-trajectory history-dependent estimate. In dissipative clock s=integral nu X/Y dt, original initial s'=11nu and eta(s)=(95 sqrt(2)/(69696 nu²))s²+o(s²) for the chosen unit datum. Scaling does not change this dimensionless clock coefficient.

## Exact angular viscosity vs axisymmetric supply
Let v=P_0u, a=P_{M<=|m|<2M}u, c=u-v-a, integer M>=2. Use fixed rotation axis and physical Cartesian gradient. Rotation equivariance and incompressibility give the exact energy identity
 E_a'=-nu Y_a-int a^T S(v) a + Phi_a,
 Phi_a=-<a,(a.grad)c+(c.grad)c>.
Transport by v,c cancels, v-v cannot feed a, v-c and c-v preserve the complementary angular support, and a-a cannot land in a. No assumption of small c. The cylindrical basis derivative shifts angular frequencies by at most 1, hence
 Y_a>=int |partial_theta a_cart|²/r² >=(M-1)² int |a|²/r².
If A_v(t)=ess sup r² lambda_max(-S(v)) is finite, then
 E_a'+[nu-A_v(t)/(M-1)²]Y_a <= Phi_a.
In particular if A_v<=(1-delta)nu(M-1)², 0<delta<1, on [s,t], then
 delta nu int_s^t Y_a <= E_a(s)-E_a(t)+int_s^t Phi_a.
This gives a rigorous geometry-dependent angular damping gate with the remaining supply from other angular modes isolated, not a general estimate of A_v. If c=0 at one time, Phi_a=0 at that time; the adverse control above shows c need not remain zero.

Integration by parts gives |Phi_a|<=sqrt(Y_a)(||a||4 ||c||4+||c||4²). Under the gate, Young implies E_a'+delta nu Y_a/2 <= (||a||4 ||c||4+||c||4²)²/(2 delta nu). Energy inequality only yields L_t^(8/3)L_x^4, not the L_t^4 L_x^4 sufficient to integrate this bound on arbitrary finite prefixes up to hypothetical blowup. No weighted P0 closure. Full angular projection in this section (not the high spatial truncation); an additional mixed spatial donor source is required for the truncated P0 energy identity.

## Reproduction of exact local checks
Run Python with SymPy; represent each field as polynomial times exp(-k q). Define D(f,x,k)=diff(f,x)-2*k*x*f; form a=[D(p,y,1),-D(p,x,1),0], p=x²-y²; B_i=sum_j a_j D(a_i,x_j,1) times exp(-2q); curl with D(.,.,2). Integrate each monomial x^i y^j z^l exp(-k q): zero for any odd power, otherwise product Gamma((n+1)/2)/k^((n+1)/2). Use k=2 for energy, gradient, Laplacian squares; k=4 for curl B squares. Local SymPy actual outputs above, no numerical PDE simulation.
Next: bound Phi_a along same trajectory in a dissipative clock and connect to signed P0 exposure, not a claim that angular complements disappear. Need genuine critical weighted history estimate; global R3 remains OPEN.
