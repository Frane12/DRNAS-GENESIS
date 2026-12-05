# PRESSURE-BAND-PULSE04 — fixed-energy actual local-solution obstruction to an energy-only temporal modulus

Inactive analytic pre-admission proposal for #153, stacked on #271 head 3657bf2a78096b0085bbc4d840b51fba4061f952. Its actual run 47552779839 and artifact 15946018187 were inspected (arithmetic success; independent continuum review pending). This is a different question from the instantaneous #248/#251 and from the active Z-COLLAPSE workers: can arbitrarily small *integrated ordinary dissipation*, at fixed total initial energy, by itself force small signed velocity-band recharge on arbitrary short intervals of actual NS solutions? No new native solver query, active registry entry or trajectory simulation. Domain is unforced classical incompressible NS on R3, fixed nu>0, smooth compactly supported solenoidal initial data, their actual local smooth solutions and normalized pressure. No T3 or forced/fractional inference. No literature-wide novelty claim. Analytic review PENDING.

## 1. Statement and quantifier

Fix any E_*>0 and nu>0. There are smooth compactly supported solenoidal initial velocities u_s(0), all with kinetic energy E_*, and actual smooth solutions on I_s=[0,tau/s²], s tending to infinity, and fixed-in-time thresholds L_s=sL, L>0, such that

    int_I_s ||grad u_s||2² dt = O(s^-1),
    liminf_s nu^-3 int_I_s [Bwork_Ls[p_s] - nu Dband_Ls] dt > 0.

Here X_lambda=1/2 int (m-lambda)_+², m=|u|, n=u/m on m>0,
D_lambda=int_(m>lambda) [|grad m|²+m(m-lambda)|grad n|²], Dband_L=int_L^(2L) D_lambda d lambda, Bwork_L=int B_L(m) p n.grad m, B_L=0 below L and (min(m,2L)²-L²)/(2m) above L. These are full PDE quantities as in #259. In fact the net band work equals the change in int_L^(2L) X_lambda d lambda. The same positive lower limit holds with p replaced by the adaptive near-high pressure of #271, conditional on that analytic endpoint derivation, because the removed work is bounded by C nu^4/E_* int_I_s G. The obstruction is to a uniform modulus over **all data of a fixed energy and viscosity, arbitrary local intervals and levels** that tends to zero as interval length and integrated ordinary dissipation tend to zero. It does NOT concern a modulus depending on the entire initial field, the special first-hitting times t_L, or a terminal sequence of ONE fixed solution. It is not a blowup example.

## 2. Positive pressure seed, using a general compact swirl

Let r=|x|, c=x3/r, f(r)>=0 smooth radial, nonzero, compactly supported (constant near zero suffices), w=f(r)(-x2,x1,0) and d=curl(x3 w). Both are smooth compact solenoidal. In cylindrical coordinates d is poloidal, w azimuthal, hence w.d=0. The mixed pressure source of w and d is zero: under reflection in a meridian plane w transforms with opposite sign, d with the same sign, whereas their scalar mixed pressure source is axisymmetric. Thus normalized pressure for w+eps d is p_w+eps² p_d.

Set P(u)=-int |u|u.grad p = int p |u| n.grad|u|, the full cubic pressure work. P(w)=0. Its derivative at eps=0 is -int |w|d.grad p_w. The derivative of |u|u is continuous including u=0, and fixed smooth compact fields justify differentiation. With J(r)=int_0^r rho^4 f(rho)^2 d rho, the actual pressure is p_w=p0(r)-J(r)(3c²-1)/(3r³), where p0'(r)=2r f²/3 and p0(infinity)=0. Direct radial differentiation gives -Delta p_w=-2f²-2r f f'(1-c²), the actual trace(grad w)^2. The potential is smooth at the origin and decays; uniqueness of normalized pressure gives this formula. In spherical orthonormal coordinates,
    (grad p_w)_r=r f²(1-c²)+(J/r⁴)(3c²-1),
    (grad p_w)_theta=2(J/r⁴)c sqrt(1-c²),
    d_r=r f(3c²-1),
    d_theta=-(3r f+r² f')c sqrt(1-c²).
Angular moments of sqrt(1-c²) times (3c²-1)(1-c²), (3c²-1)², c²(1-c²), respectively, equal -3pi/16, 5pi/16, pi/16. Substitution and integration by parts using J'=r⁴ f² yield
    dP(w+eps d)/d eps |_(0)
       =(pi²/8) int [3r⁵ f⁴+(r f²)' J] dr
       =(pi²/4) int r⁵ f⁴ dr >0.
The boundary term vanishes by compact support and J(0)=0. This generalizes the Gaussian sign calculation of #251 to compact radial envelopes; no specific perturbation threshold is certified. Choose sufficiently small positive eps. Its cubic pressure work is strictly positive. By finite-slice Fubini, integral_0^infty P_lambda d lambda=P/2, where P_lambda=int_(m>lambda) lambda p n.grad m/m. Absolute convergence follows from int |p|m|grad m| finite for this smooth field. Partition lambda into dyadic bands (relative to any fixed positive reference speed). At least one band has Bwork_L>0.

If a velocity is multiplied by A>0 at fixed spatial scale and L by A, Bwork scales as A^4 and Dband as A^3. Pick finite A large enough that Bwork_L - nu Dband_L>0 for the resulting smooth compact seed v, at its chosen level L. For its actual local solution V, continuity of pressure work and Dband on a smooth interval implies for some tau>0
    K= int_0^tau [Bwork_L[p_V] - nu Dband_L(V)] dt >0.
We will not claim a numerical K, tau or any numerical trajectory.

## 3. Add arbitrarily diffuse energy without altering the local dynamics in the rescaled frame

Write E_v=||v||2²/2, and choose a fixed compact smooth solenoidal b supported in the unit ball, E_b=||b||2²/2>0. For sufficiently large s, set R_s=s², center c_s=10R_s e1 (or further if needed to ensure disjoint support), and
    b_s(x)=a_s b((x-c_s)/R_s),
    a_s²=(s E_*-E_v)/(E_b R_s³).
The supports at initial time are disjoint, so E(v+b_s)=s E_* exactly. Meanwhile a_s=O(s^-5/2), ||b_s||_(W^{k,infinity})=O(s^-5/2) for every fixed k, and ||grad b_s||2²=(s E_*-E_v)||grad b||2²/(E_b R_s²)=O(s^-3). There is no assumption of dynamically noninteracting solutions.

Let U_s be the actual local smooth solution with initial datum v+b_s. A common time interval [0,tau] (shrink the seed interval if necessary) and convergence U_s -> V in C([0,tau];BUC^2) follow from the standard bounded smooth mild fixed point. In detail the NS Duhamel kernel exp(nu t Delta) P_L div has L1 norm <=C(nu t)^-1/2 (differentiate the heat kernel and express the nonlocal part by the integral of third derivatives of heat kernels from nu t to infinity). BUC^2, bounded uniformly continuous derivatives through order two, is an algebra. The bilinear Duhamel map has norm bounded by C sqrt(tau/nu) times the product of the two C_t BUC^2 norms. All initial data have a common bound in this norm and converge to v in it. Contraction on a common ball gives the asserted Lipschitz continuous dependence. For each fixed finite s, the initial data also belong to all H^k; the solution is the classical finite-energy solution there by local uniqueness and persistence of Sobolev regularity on this bounded smooth interval. Equivalently extend the mild iteration in L2 with one bounded factor, then use the derivative energy estimates. The interval is determined by the common bounded norm, not by the unbounded rescaled L2 norm. V is in C_t C0_x (and so are the derivatives needed), so uniform decay of V at spatial infinity holds on this compact time interval.

Pressure gradient also converges uniformly. For a smooth tensor F, write grad T_ij F with T_ij=R_iR_j. Split the Newton Hessian by a smooth radial unit-distance cutoff. On its near part use the zero spherical mean kernel and subtract the local value of grad F, including the distributional contact term. This gives a bound C(||grad F||inf+||grad²F||inf). On its far part move the derivative to the separated kernel, whose derivative is L1 including cutoff derivative, giving C||F||inf. Hence ||grad T_ij F||inf<=C||F||_(W^{2,infinity}). Apply it to F=U_s tensor U_s-V tensor V, which tends to zero in that norm. This keeps full nonlocal pressure rather than prescribing it. For each finite s the pressure is the usual normalized finite-energy pressure.

On [0,tau], all superlevel sets {|U_s|>L} for sufficiently large s are contained in one fixed ball, since V decays uniformly and U_s->V uniformly. The band vector J_L(m)n, with J_L=int_L^(2L)(m-lambda)_+ d lambda, is continuous, vanishes below L, and Bwork_L=-int J_L(m)n.grad p. Thus the band pressure works converge uniformly in time. Likewise Dband_L has continuous integrand for (u,grad u), extending by zero below L:
    (min(m,2L)-L)_+ |grad m|² + m J_L(m)|grad n|².
Here it is understood as zero on m<=L, so no direction singularity. Uniform convergence in C^1 and common bounded support imply uniform convergence of the band dissipation. Therefore the full net band work integral for U_s tends to the strictly positive K. Ordinary gradient energy is uniformly bounded in this rescaled frame: the H1 identity and Young give G_s'<=||U_s||inf² G_s/nu. Initially G_s=||grad v||2²+O(s^-3); the common bounded mild solution norm yields sup G_s<=C independent of s. No error reset or discarded frequencies occur in this existence and convergence argument.

## 4. Rescale back to fixed energy

Define u_s(x,t)=s U_s(sx,s²t), p_s(x,t)=s² p_(U_s)(sx,s²t) and L_s=sL. The NS scaling preserves viscosity and zero forcing; E(u_s(0))=E_* exactly, and t in [0,tau/s²]. Ordinary gradient energy scales by s and dt by s^-2. Pressure band work and band dissipation each scale by s² (including the scaling of the level integration); their time integrals are invariant. Consequently
    int_I_s G(u_s) dt <= C tau/s ->0,
    int_I_s (Bwork_Ls[p_s]-nu Dband_Ls(u_s)) dt -> K>0.
The exact kinetic energy equality also gives the vanishing kinetic energy loss nu int G. Applying #271 to every physical slice gives |int_I_s (Bwork_Ls[p_s]-Bwork_Ls[p_near]) dt|<=C nu^4/E_* int_I_s G ->0, so its remaining near signed net work has the same positive limit, conditional on that parent's analytic bound. This is an actual-local-solution existence argument, not independent spatial profiles treated as a trajectory. No solution is claimed singular, and no finite-grid computation is used to establish the limit.

In particular no uniform function eta(h,q) tending to zero as (h,q)->(0,0), depending only on E_*,nu, can bound this dimensionless signed near net work on all such solution intervals, with h measured relative to a fixed time reference and q=nu/E_* int G. This rejects an ordinary-energy-only uniform temporal absorption/depletion route, even with signed pressure and band dissipation retained. A bound depending on initial critical norms, spatial tails, positive/negative occupation, prior state history or the special first-hitting t_L of ONE trajectory is not rejected. Indeed the band is already populated at the start of these pulses. The next valid obligation is a same-trajectory estimate preventing sustained repeated high-level recharge from the actual evolution. Global regularity UNKNOWN.

External Alpoge–Buckmaster repo main ad53419de079eb8f95f60313473374624a348546, lean/NOTICE checked 2026-12-05; no supplied certificate or reproduced profile. CLAIMED/PENDING, not a confirmed classical counterexample. Our local pulses do not disprove or establish their proposed construction.

## 5. Arithmetic and gate status

Local finite Fraction replay: angular 3, radial 12, ballast 2241, scaling 504, adverse 63 (2823 total). Separate local SymPy integration directly confirmed the three angular values and radial/parts identities for k=1..4. Polynomial radial fixtures are arithmetic integration examples; the proof uses arbitrary smooth compact f, not a nonsmooth fixture or a time integration. Local Python source SHA256 11013169b62f4a62431c049426aa83c26480e06cdcc278a1609ec636161de470. PR-only arithmetic CI is not a native research experiment. Proposed inactive typed obligation R3-PRESSURE-BAND-PULSE04-SAME-TRAJECTORY-RECHARGE; reviewed source integration, native CORE selection and independent model/proof/NHC checks required before any active route. No main, ledger, scheduler, prior certificate or active registry changes. Analytic review PENDING, native_CORE NOT_RUN, universal_regularity UNKNOWN.
