# NS R3 VORTEX-LOCK20 — orientation-free momentum test and gradient cost of isolation

Research-only successor to LOCK19 #254 exact head 3cec56d734037bf316fedbb19b2c0c24b12b6dc7 (arithmetic audit 47505580048 succeeded). Whole-space unforced incompressible R3, constant nu>0, smooth finite-energy prefix. Fixed center, radius and compact time window for each application. No geometric ansatz or bound on actual stress orientation variation is assumed. No literature novelty or global regularity claim. Main, active registry, scheduled orchestration, prior certificates and proof memory unchanged.

## 1. Inertial normalization

Fix a, R>0 and [t0,t1], h=t1-t0>0. As in LOCK19 define
 C_R(t)=int_{B_R(a)} u tensor u dx,
 B_R(t)=int_{|x-a|>R} min(1,(2R/|x-a|)^5)|u|^2 dx,
 E_*=(1/h)int tr C_R dt>0.
Set y=(x-a)/R, theta=(t-t0)sqrt(E_*)/R^(5/2), U=R^(3/2)u/sqrt(E_*), normalized pressure P=R^3 p/E_*. The equation is U_theta+P_L div(U tensor U)=mu Delta U, with mu=nu sqrt(R)/sqrt(E_*)=1/Re_*, and theta in [0,kappa], kappa=h sqrt(E_*)/R^(5/2).
Write C(theta)=int_{B_1} U tensor U dy, C^o=C-tr(C)I/3, and define
 beta=(1/kappa)int ||C^o||_F dtheta,
 epsilon=sup B_R/E_*,
 M^2=sup ||U||_2^2,
 Dbar=(1/kappa)int ||grad U||_2^2 dtheta.
The average of tr(C) equals 1, hence M>=1. M is a global/core energy ratio, not a local regularity premise automatically bounded at a singularity. Dbar is gradient activity, not the physical energy loss. By change of variables
 Dbar=R^2/(h E_*) int_t0^t1 ||grad u||_2^2 dt,
 (E(t0)-E(t1))/E_*=mu kappa Dbar,
 where E(t)=||u(t)||_2^2/2. All normalized parameters are invariant under NS scaling of the window.

The exact LOCK19 momentum probe gives for EVERY absolutely continuous symmetric trace-free S(theta) with ||S||_F<=1:
 |(1/kappa)int S:C dtheta| <= C0 [sqrt(epsilon)(2/kappa+(1/kappa)int||S'||_F dtheta)+epsilon+mu sqrt(epsilon)].
We use its already derived annular Newton-potential Hessian identity and scale-independent constants. No pressure-source truncation. Analytic premises of LOCK19 still require independent review.

## 2. Choose a smooth stress test instead of the rapidly rotating direction

Let eta be a fixed nonnegative smooth Gaussian of unit integral, eta_sigma(y)=sigma^-3 eta(y/sigma), 0<sigma<=1, U_sigma=eta_sigma*U. Sigma is frozen within this window. Put C_sigma=int_B1 U_sigma tensor U_sigma dy, C_sigma^o its trace-free part. Choose
 S(theta)=C_sigma^o(theta)/M^2.
This is admissible since ||C_sigma^o||_F<=tr C_sigma<=||U_sigma||_2^2<=M^2. In particular S needs no division by the instantaneous anisotropy, works through zero eigenvalue gaps and arbitrary changes of direction, and is not assumed to be a velocity field.

Spatial approximation follows directly from translations in H1:
 ||U-U_sigma||_2<=sigma (int |y|eta(y)dy)||grad U||_2,
 ||C^o-C_sigma^o||_F<=2 M ||U-U_sigma||_2.
Use contraction of trace-free projection and the exact tensor telescope. Thus
 (1/kappa)int S:C >= (1/(kappa M^2))int ||C^o||_F^2 - C M sigma sqrt(Dbar)
 >= beta^2/M^2 - C M sigma sqrt(Dbar)
by Cauchy in time. Constants here and below finite universal, depending on the fixed Gaussian and probe.

The full projected momentum gives
 (U_sigma)_theta = -eta_sigma*P_L div(U tensor U)+mu Delta eta_sigma*U.
Plancherel bounds the L2 norm of the tensor-to-vector kernel of the first operator by C sigma^(-5/2): the Leray symbol is an orthogonal projection and the derivative symbol contributes |xi|. Equivalently use the pointwise Fourier bound ||hat(U tensor U)||_F<=||U||_2^2. Young bounds the second term by C mu sigma^-2 M. Therefore
 ||(U_sigma)_theta||_2<=C (sigma^-5/2 M^2+mu sigma^-2 M).
Since the ball is fixed, ||S'||_F<=2||U_sigma||_2 ||(U_sigma)_theta||_2/M^2
 <=C (M sigma^-5/2+mu sigma^-2).
This is an actual momentum estimate, not the assumption that the true unsmoothed orientation changes slowly. It retains all pressure via the Leray projection.

Combining yields the central bound, for EVERY 0<sigma<=1:
 beta^2/M^2 <= C [M sigma sqrt(Dbar)
    +sqrt(epsilon)(2/kappa+M sigma^-5/2+mu sigma^-2)
    +epsilon+mu sqrt(epsilon)].
No optimized numerical C is asserted. For epsilon=0 the bound directly forces beta=0 by sigma->0 on any compact smooth window. It does not impose a common bound on gradients across different windows.

## 3. Quantitative gradient cost without an orientation hypothesis

Consider a sequence of such windows with M<=M0, kappa>=kappa0>0, 0<mu<=mu0 and beta>=beta0>0. All four bounds are explicit hypotheses, not claimed for arbitrary singular scenarios. If epsilon->0, choose sigma=epsilon^(1/7) (for epsilon<=1). Then if Dbar remained bounded the right side would tend to zero: the approximation and nonlinear terms are O(epsilon^(1/7)), the viscous smoothing term is O(epsilon^(3/14)). Thus bounded gradient activity cannot support isolated persistent anisotropy even with unbounded orientation variation.

More quantitatively let sigma=K epsilon^(1/5), with K sufficiently large depending on beta0, M0 and the universal constants, so the nonlinear term C M0 K^(-5/2) is less than beta0^2/(4 M0^2). For sufficiently small epsilon this sigma is <=1 and all the remaining terms other than C M sigma sqrt(Dbar) have sum less than beta0^2/(4 M0^2): the viscous smoothing term is bounded by C mu0 K^-2 epsilon^(1/10). It follows
 Dbar >= c epsilon^(-2/5),
 with c>0 and the smallness threshold depending on the indicated bounds. No bound on time variation of the original C^o direction is required. This is a genuine necessary gradient cost for persistent anisotropy under the stated window conditions, not a lower bound for all possible vortex reorientation.

## 4. Coupling to the physical energy budget and limits

With Delta=(E(t0)-E(t1))/E_*, the exact energy identity gives
 Delta=mu kappa Dbar >= c mu kappa epsilon^(-2/5)
for small epsilon and the hypotheses of section 3. Thus
 epsilon >= (c mu kappa/Delta)^(5/2)
if Delta>0. In particular, if Delta/(mu kappa) remains bounded, epsilon cannot tend to zero under the above hypotheses. This eliminates the rapidly rotating anisotropic isolation escape of LOCK19 in that regime. The inequality is meaningful only on the stated sequences of smooth windows, not an unconditional lower bound on exterior energy.

Important limitations: (i) beta may tend to zero because actual stresses isotropize, as already shown by the compact three-profile construction in LOCK19. The present detector cannot exclude that. (ii) M can diverge if core energy becomes small relative to total energy. (iii) mu can tend to zero in inertial coordinates, so a divergent Dbar need not cost a divergent amount of physical energy. For example the abstract normalized scalar ledger epsilon=n^-5, Dbar=n^2, mu=n^-3, kappa=1 has Dbar=epsilon^-2/5 but Delta=1/n->0. This merely demonstrates that the necessary inequalities plus finite energy do not exclude every limiting parameter regime; NOT a realizable NS trajectory. (iv) even the proven lower gradient cost does not bound the critical signed feed of LOCK10 or the phase-weighted duty integral of LOCK18. Need a dynamical argument covering isotropic, vanishing-energy, nonisolated and high-Reynolds-number regimes; do not identify gradient cost with dissipation when mu vanishes.

## 5. Executed checks and status

Executed exact BigInt JavaScript checks in this turn, before committing: {"tensor_cases":512,"scale_conversion_cases":512,"decay_exponent_cases":512,"scalar_escape_cases":512,"isotropic_control":1,"scope":"exact finite tensor algebra and scalar exponent checks; not a numerical Navier-Stokes solution or proof verification","native_CORE":"NOT_RUN","universal_regularity":"UNKNOWN"}. These test trace-free stress contraction, tensor comparison/alignment, physical scaling, exponent balances and the scalar/isotropic limitations. The continuum estimate is derived analytically above, not proved by the finite tests. Reproduce node research/challenges/ns_r3_vortex_lock20.js. No fluid trajectory, native CORE decision or independent mathematical audit; exact-head CI pending at creation. PR-only reproduction audit, no new recurring workflow or registry/main changes. Universal regularity UNKNOWN.
