# NS R3 FEEDING-OBSTRUCTION03 — rotating witness and local feeding lifetime

Parent: #211 at cc0d91f2910ddf10bbd29636ccc8dfc920425009, related #209 and #153. Scope: incompressible unforced NS on R3, fixed positive viscosity, smooth Schwartz initial data. This is a new analytic initial-field / uniform short-time obstruction, not global regularity, trajectory simulation, or native SAT. Parent remains unmerged; draft only. No new standalone workflow, registry activation, scheduler or main changes.

## 1. Exact rotating initial fields and full pressure

Let X=(x,y,z), R=|X|, c real, sigma in {-1,+1}.
Define
    w_c=exp(-R^2/2)(x(1-z^2)-c y, y(1-z^2)+c x, z(x^2+y^2-2)),
    w=sigma w_c.
Both are odd Schwartz solenoidal fields. At the origin grad w_c=A=S+cJ with S=diag(1,1,-2) and J_12=-1, J_21=1, other entries zero. Curl w_c(0)=(0,0,2c). Let pressure p=N*q, N=1/(4 pi R), q=tr((grad w)^2), the full decaying pressure on R3. Pressure is independent of sigma. The contracted Hessian kernel of #211 gives
    mean[(n.S.n) exp(R^2) q(Rn)] =
        8(c^2+3)R^2/15 - 32 R^4/105 - 8 R^6/105.
Consequently tr(S Hess p(0))=4(7c^2+15)/35. The delta term cancels against trace-free S. Constant pressure cancels from the flux exactly by incompressibility.

For K(r)=int_B |w|^2/2, F(r)=int_boundary (p+|w|^2/2) w.n (positive outward), D(r)=int_B w.Delta w, the exact leading coefficients are
    K/(4 pi r^5) -> (c^2+3)/15,
    F/(4 pi r^5) -> sigma*2(49c^2-75)/525,
    D/(4 pi r^5) -> -2(5c^2+21)/15.
Indeed K uses tr(A^T A)/30; F uses sigma[tr(A^T A S)+tr(S Hess p(0))]/15 by spherical fourth moments. grad Delta w_c(0)=-7S-5cJ gives D via tr(A^T grad Delta w_c(0))/15. Oddness of velocity and evenness of pressure control the Taylor remainders. The initial local energy equation is K_t=-F+nu D, including viscous boundary transport (D is not simply minus the ball dissipation). For sigma=+1 the leading flux flips at |c|=5 sqrt(3)/7. No universal critical rotation or radius is asserted.

## 2. Simultaneously inward mechanical flux, positive net core-energy growth and stretching

Choose w=-w_2. Then K/(4 pi r^5)->7/15, F/(4 pi r^5)->-242/525 and D/(4 pi r^5)->-82/15. Thus K_t/K -> 242/245 - (82/7)nu at t=0. At the center u=0, omega=(0,0,-4), strain along z is +2 and Delta omega(0)=-5 omega(0). The vorticity equation gives partial_t omega(0)=(2-5nu)omega(0) initially. Both core energy and vorticity magnitude increase initially for 0<nu<121/1435 (nondimensional reference field units), for sufficiently small fixed r. The conclusion is instantaneous, not a proof of long-term growth.

## 3. Uniform short-time obstruction to an energy-clock modulus

Fix physical viscosity nu>0, gamma>0, radius limit r0>0. For b>=1 prescribe u_b(0,x)=b^(3/2) w(bx). This is fixed initial energy E0=23 pi^(3/2)/8 in the reference units, not fixed-viscosity NS scaling. Write u_b(t,x)=b^(3/2) v_mu(t b^(5/2), bx) where v_mu solves NS with initial w and viscosity mu=nu b^(-1/2). Pressure scales by b^3. The inverse transformation yields a genuine fixed-nu local NS solution; the time scale is b^(-5/2). For each b, the data are smooth; the family does not have bounded initial H^s norms in physical coordinates.

Uniform local existence argument: take integer s>=7 and mu in [0,nu]. The standard divergence-free H^s energy estimate for Euler/NS gives d||v||_Hs/dtau <= C_s ||v||_Hs^2 (the viscosity term is nonpositive). Standard local smooth existence and continuation, or regularization and this estimate, gives a common tau_0>0 and a common H^s bound M. The projected PDE bounds partial_tau v uniformly in H^(s-2) using the common bound, mu<=nu, bounded Leray projection and the Sobolev product estimate. Thus ||v_mu(tau)-w||_H^(s-2) <= C tau uniformly. Pressure is the full Riesz-transform quadratic p_mu=R_i R_j(v_i v_j), and its differences are bounded in H^(s-2) by velocity differences there. Sobolev embedding controls the traces in F, and the volume integrals K and D; all three are uniformly continuous at tau=0. No pressure truncation or assumption on future sign is used.

Choose a fixed reference radius r_* small enough that F_w(r_*)<0 and K_w(r_*)>0; D is finite. For all sufficiently small mu, K_tau(0,r_*)=-F_w+mu D_w is bounded below by a positive constant. Shrink the common time tau_0 if needed using the uniform continuity just established. There exist f0,k0,k1,g0>0 independent of mu in [0,mu_*] with -F_mu(tau,r_*)>=f0, k0<=K_mu(tau,r_*)<=k1, K_tau(tau,r_*)>=g0 throughout [0,tau_0]. These are existence constants, not computed certified numerical margins.

Let
    a_b(t)=sup_(0<r<=r0) [-F_b(t,r)]_+/(K_b(t,r)+gamma r^3),
    Z_b(t)=||curl u_b(t)||_2^2/2,
    T_b=tau_0 b^(-5/2).
For large b, r_*/b<=r0 and mu<=mu_*. The exact change of variables yields K_b(t,r_*/b)=K_mu(tau,r_*), F_b=b^(5/2) F_mu(tau,r_*), Z_b=b^2 Z_mu(tau). Therefore
    int_0^T_b a_b dt >= tau_0 f0/(k1+gamma r_*^3) > 0,
    int_0^T_b Z_b dt <= b^(-1/2) tau_0 M^2/2 -> 0,
    K_b(T_b,r_*/b)-K_b(0,r_*/b) >= g0 tau_0 > 0.
The Z bound uses the standard Fourier H^s norm which dominates the curl L2 norm (or an equivalent norm with an immaterial constant). In particular no uniform estimate int_0^t a <= A(E0,nu,r0,gamma) int_0^t Z can hold for all data at fixed E0 and all sufficiently small t. More generally no modulus Psi with Psi(s)->0 as s->0 can bound int a in terms of int Z uniformly over this family. The statement even excludes a modulus depending jointly on t and int Z that vanishes as both approach zero at fixed E0,nu,r0,gamma. It does NOT disprove an integral estimate with a positive datum-dependent or even energy-dependent additive constant, a full-data bound, a fixed-horizon bound, a geometric/trajectory-conditioned criterion, or finite-time regularity. The family changes initial data with b; this is not an infinite cascade in one solution.

## 4. Replay and remaining obligation

Companion ns_r3_feeding_obstruction03.py executed locally with SymPy; exact symbolic divergence, pressure moment, K/F/D, c=0 parent regression, reversed c=2 ratios, vorticity derivative, and eight scaling fixtures passed. Tested local source SHA256: 76e92a0ec9ca0128b4e467fcf257d2b528d1a839719128f18b3c241af639477b. No numerically computed trajectory, no independently certified time or constants. The uniform-time argument uses standard local PDE estimates and still requires independent analytic review. native_new_decision=NOT_RUN; universal_regularity=UNKNOWN. Do not equate any GitHub CI success with independent proof verification. No independent proof replay checker is claimed.

Next target: a datum-dependent bound on cumulative adverse feeding or a scale-to-scale return/cancellation estimate that rules out infinitely many consecutive inward growth episodes along the SAME solution; local energy alone does not provide it. Study the signed local energy balance including full pressure and viscous boundary transport; do not assume negative mechanical flux must switch sign within a universal time. If using a moving/adaptive core, include motion of the boundary. Existing orchestrator gates, reviewed integration and source pins must precede activation.
