# DRNAS YO-YO — deformation-weighted pressure renewal 11
17 December 2026. Prewrite HEAD c094a32f2fb8d759ebbc9f7afa4507107dd93e08. Additive to weighted localization 10 c094a32f and Lagrange damping 09. Exact smooth-prefix inequalities and new archived diagnostics; no new solver run or global regularity claim.

## 1. Conditional control of pressure and marker gradient on R3
Use physical integrals, viscosity nu>0, smooth decaying unforced solenoidal u, E0=||u(0)||2²/2, Y=||grad u||2², transported weight chi=phi² with phi smooth, nonnegative, D_t phi=0. Let E_chi=||phi u||2²/2, X=||grad(phi u)||2², G_j=||grad phi||_j, V_chi=||phi u||2^4/||phi u||4^4, where E_chi>0. From 10,
 E_chi'=2 int p phi u.grad phi -nu X+nu int |u|²|grad phi|².
Pressure is canonical decaying Poisson pressure p=sum_ij R_i R_j(u_i u_j) on R3. Let C_p be a finite L^(3/2) pressure operator constant, including the tensor contraction, so ||p||_(3/2)<=C_p ||u||3². No numerical sharpness claim for C_p. Sobolev S=3(pi/2)^(4/3), interpolation and total energy give ||p||_(3/2)<=C_p sqrt(2E0 Y/S). Holder with exponents (3/2,6,6) gives
 |J_p|<=2 ||p||_(3/2) ||phi u||6 G6 <=2 C_p sqrt(2E0 Y) sqrt(X) G6/S.
For any 0<delta<1, Young absorbs delta nu X; the marker cost satisfies int |u|²|grad phi|²<=Y G3²/S. Consequently
 E_chi'+(1-delta)nu X <= Y C_chi(t),
 C_chi=nu G3²/S + 2 C_p² E0 G6²/(delta nu S²).
Using the effective-volume Sobolev bound X>=2S E_chi/V_chi^(2/3) gives a conditional signed-independent comparison
 E_chi'+a(t) E_chi <= Y C_chi, a=2(1-delta)nu S/V_chi^(2/3).
Thus E_chi(b)<=E_chi(a0) exp(-int_a0^b a)+int_a0^b exp(-int_r^b a) Y(r) C_chi(r)dr. The right side bounds the actual net forcing; absolute pressure estimate loses cancellation and is not equal to physical input. If marker gradient norms uniformly bounded, total forcing upper budget <=sup C_chi * E0/nu by global energy identity. No uniform bound on relative J/E_chi, no claim of finite-time breakdown exclusion. Even finite additive work on all scales can allow concentration with diminishing energy. On periodic normalized means do not apply the R3 Sobolev inequality unchanged.
Dimensions: G3 dimensionless, G6 L^(-1/2), C_chi L²/T, a T^-1. All assumptions on marker integrability apply separately at every smooth time.

## 2. Exact evolution of deformation cost
D_t grad phi=-(grad u)^T grad phi. For p=3,6, differentiating and using volume preservation yields
 (log G_p)'=-a_p(t),
 a_p= [int |grad phi|^(p-2) grad phi.S grad phi]/[int |grad phi|^p].
Assume nonzero G_p; zero gradient is a separate trivial case. Then G_p²(t)=G_p²(0) exp(-2 int_0^t a_p). Antisymmetric velocity gradient cancels. Inserting in C_chi gives explicit history weights for the pressure/geometry forcing bound. Sufficient for finite integrated upper forcing cost is sum_(p=3,6) int Y exp(-2 int_0^t a_p)dt<infty. In particular uniform lower bounds for the signed primitives int a_p suffice. This is a new conditional route to control the unresolved geometric marker-gradient cost; incompressibility alone preserves marker distribution, NOT gradient norms. No universal sign of a_p, no numerical values of a_p inferred from energy-only files. Pressure influences strain through its Hessian, but no closed evolution or universal phase relation is asserted.

## 3. Completed 96-grid material campaign, independent postprocessing
Run 49947618894 now completed all 7 jobs at latest checked list. Actual artifact ZIPs downloaded and parsed with Python:
- ref96 17068204230, SHA256 dfcd754b11c5075b6a83fe8e4dc76752977da5dc08a6e6e6c0c24c23e5188d17
- strong96 17068254496, SHA256 71c8e5689b5f63d1a07df0a63684a379b92a4113994ddd500dbd70e4831e3b4f.
Same spatial geometry, nu=.07, 32768 Sobol particles seed19, sample spacing .025, 0..4, amplitudes A=1 and 2. Periodic T3 not wall-bounded pipe. Particle weighted energies and gradient-convention fluxes, not physical directional coherence. At t=1,2,4, retained package fractions A1=.47292677,.29815282,.14492212; A2=.45068130,.24971142,.11941841. Final total energy fractions .29195331 and .28843204. All adjacent saved particle-energy increments negative. Max sampled J/D .20494298 vs .33385804. First particle sign crossing .70377808 vs .42040794; marker .69556872 vs .43173486. A1 one sampled interpolated reversal in both methods; A2 particle five, marker three. Different seed and 131072 particles at 64 give only three; exact count not certified.
Integrated Jp/Echi0, Jnu/Echi0, D/Echi0 over 0..4 (trapezoid): A1=-.0209246063,+.0343098753,.8685047870; A2=-.0586221454,+.0572782217,.8791747849. Max cumulative particle balance residual 4.16396e-5 and 1.48019e-4. At A2 independent evolved N64 vs N96 with same seed, max absolute particle energy difference /initial N96 Echi=3.217e-6; flux difference /initial Echi=5.794e-5 (rate). Very good grid agreement for these diagnostics, but marker-particle maximum normalized flux discrepancy .07358838 (A2) and .01328650 (A1); independent quadrature error persists. No continuum certification or inference of universal period. At fixed nu, increasing A increases Re; observed faster package energy loss and stronger relative recharge do not establish a general monotone amplitude law. Raw fields absent; no values of V_chi,G3,G6 or a_p evaluated.
Recent Actions also show separate no-slip FEM run 49950351217 in progress when first checked, prior run 49950224804 failed; not duplicated or analyzed here. Next priority: extract or record marker gradient norms, signed strain alignment and V_chi on the same core trajectories with independent particle refinement; evaluate conditional forcing deficit rather than repeat energy-only fits. Global R3 OPEN.
