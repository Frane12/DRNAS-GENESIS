# NS R3 NEMESIS PRESSURE-TAIL01 — absolute pressure obstruction and signed work
Inactive research proof adapter, stacked on LOCK14 #247 at da79205272f16568edae235de50b0a2bd92e7460 (arithmetic CI 47502332657 succeeded). LOCK13 #246 arithmetic CI 47501643418 succeeded. No native CORE admission, PDE trajectory, independent theorem audit, registry/scheduler/main modification, or global regularity claim. This is an analytical negative control, not a new active worker.

## 1. Scope and candidate
For fixed Gaussian scale b>0, v=u-S_b u, X=||v||_3, W=X^3, m=|v|, p=p[v]=R_i R_j(v_i v_j) with decaying gauge, G=||grad u||_2^2, Lambda=G/b, p_lo=p 1_{|p|<=Lambda}, p_hi=p-p_lo. Hölder and the L^(3/2) pressure bound imply
int m p_lo^2 <= X ||p_lo||_3^2 <= Lambda X ||p||_(3/2) <= C Lambda W.
Using Cauchy/Young in the L3 balance, the low-pressure work can be absorbed at any fixed positive fraction of viscosity, with remaining log-budget bounded by C int G/(nu b). The sufficient absolute high-pressure budget is
B_b(t) = int m |p_hi|^2 / (nu (nu^3+W)).
Its time integral is not known to be finite for arbitrary solutions. Retaining signed work in LOCK13 is weaker and may be essential.

## 2. Exact smooth scaling control
Let w(y)=(-y_2,y_1,0) exp(-|y|^2). This Schwartz field is divergence-free. Write E_w=||w||_2^2/2=sqrt(2)pi^(3/2)/16 and G_w=||grad w||_2^2=5sqrt(2)pi^(3/2)/8; G_w/E_w=10. The full Poisson pressure q=p[w] is nonzero: its negative Laplacian is tr((grad w)^2), equal to -2 at the origin. Hence int |w| q^2>0 (w vanishes only on the axis, q is smooth). No pressure amplitude is guessed.

For ell>0 and a>=1 set u_ell(x)=ell^(-a) w(x/ell). Then E=ell^(3-2a) E_w, G=ell^(1-2a) G_w, v=ell^(-a) w_ell(x/ell), w_ell=w-S_(b/ell)w. By Gaussian Young estimates, w_ell->w in L3 and L6 as ell->0. Thus q_ell=p[w_ell]->q in L^(3/2) and L3 by bounded Riesz transforms, and int |w_ell| q_ell^2 -> int |w| q^2>0. The scaled pressure threshold is delta=ell^(2a)Lambda=ell G_w/b ->0. The discarded low contribution is at most delta ||w_ell||_3 ||q_ell||_(3/2), which tends to zero. Consequently
int m |p_hi|^2 = ell^(3-5a)(C_w+o(1)), C_w=int |w|q^2>0,
W=ell^(3-3a)(||w||_3^3+o(1)).
For a=3/2 these are genuine smooth admissible initial states with EXACTLY FIXED E=E_w; B_b is asymptotic to a positive constant times ell^-3, whereas G=G_w ell^-2. Thus no instantaneous estimate B_b<=C(E,b,nu)G holds for every such initial state at the same energy. This is an obstruction to an energy-only pointwise estimate, not to an integral estimate derived from evolution or depending on the full initial datum.

## 3. Exact contracting energy-law countercontrol
For a=1 and ell(t)=sqrt(20nu(T-t)), u(t)=ell(t)^-1 w(x/ell(t)), E(t)=ell(t) E_w and E'=-nu G with G=G_w/ell. Thus int_0^T G finite and E->0. Normalized pressure is the exact full-space Poisson pressure. The preceding asymptotics imply B_b(t)~C/(T-t) with C>0 and divergent integral, even though the residual L3 norm stays bounded. By axisymmetry and reflection symmetry, the fixed Gaussian convolution and residual preserve pure azimuthal velocity. Its pressure is axisymmetric and v.grad |v|=0, so the signed pressure work P_v=int p[v] v.grad |v|=0 at every time. Neither pure pressure magnitude nor its absolute tail measures the signed recharge.

This is NOT a Navier-Stokes trajectory. In cylindrical coordinates the axial momentum equation for pure azimuthal velocity would impose partial_z p=0; decay then forces p=0, contradicting the nonzero radial centripetal acceleration. It also cannot obey the full cubic norm balance for unfiltered u: W is constant and P_u=0 while D>0. Do not extrapolate this control to a finite-time singular NS solution. It only demonstrates insufficiency of the global energy law plus pressure Poisson and proves failure of the instantaneous fixed-energy estimate on admissible initial fields.

## 4. Frontier
Do not discard the high-pressure criterion as a sufficient condition. Seek signed phase cancellation, optimal speed-conditioned pressure residual and negative geometric squares (LOCK13), and the actual time-pressure/Hessian identities (LOCK14) with all filter cross terms if used. Need a uniform signed integral upper bound derived from full momentum. No assumption of an obligatory sign change or invariant radial-swirl class. Universal regularity UNKNOWN. Native CORE NOT_RUN; registration/admission must precede an active worker.

## 5. Executed checks
Local SymPy 1.14.0 checks: divergence, Laplacian, pressure-source sign, zero directional derivative of speed squared, exact energy and dissipation integrals, exact exponent identities for a=1 and 3/2, contracting energy-law identity. Reproduce python research/challenges/ns_r3_nemesis_pressure_tail01.py. This audit checks exact algebra, not the analytic proof automatically or an NS trajectory. Independent review pending.
