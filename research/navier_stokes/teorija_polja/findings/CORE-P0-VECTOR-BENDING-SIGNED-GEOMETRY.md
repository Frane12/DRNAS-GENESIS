# P0 — vector vortex-line bending, signed geometry and the angular dissipation budget
16 Dec 2026. Continuation of 9f7b745 (internal cascade), 979bbf6 (centered radial variance), 20a2d2e (record clock), coordinated with new orchestrator main b1704342219b40f9a840d709dbb11c4855734348 (mixed-band record clock and reserve gate). Prior RAW-TERMINAL-HELICITY29, RAW-GRAM-TRIAD33 and GRAND03 inspected: no repeat of helical kernel or two-point direction criterion. Distinct addition is local vector curvature/divergence weighted by vorticity, angular dissipation and signed velocity alignment, composed with the current P0. Standard vector calculus, no claim of bibliographic novelty. Smooth unforced finite-energy solenoidal R3 prefix, sufficient regularity for integration by parts; physical norms, unitary Fourier. Fix M=2K in each record block, w=P_{>=M}u and v=u-w, Y_h=||grad w||2², X_h=||Delta w||2², e=||w||2², E_h=e/2.

## Exact vector bending identity
Let omega=curl w=a xi, a=|omega|, xi unit where a>0, kappa=(xi.grad)xi, d=div xi. Solenoidality gives xi.grad a=-a d and kappa perpendicular to xi. Then
    (omega.grad)omega=a²(kappa-xi d).
P_h=int omega.(omega.grad)w = -int a²[w_perp.kappa-w_parallel d],
H=2P_h=-8 int det sym grad w.
Here w_parallel=w.xi, w_perp=w-w_parallel xi; use zero weighted integrands on a=0. This is obtained by integration by parts with div omega=0, not a local equality for the stretching density. At zeros the weighted identities hold a.e. by Sobolev chain rule, since grad omega=0 a.e. on its zero set. For fixed sharp cutoff no Lp multiplier assumption, and the smooth-prefix H2+ regularity suffices for the weighted terms.
Define
    D_a=int |grad a|²,
    D_theta=int_{a>0} a²|grad xi|²,
    D_b=int_{a>0} a²(|kappa|²+d²/2).
Then X_h=||grad omega||2²=D_a+D_theta, D_b<=D_theta. In a tangent frame xi=e3, the third row of grad xi vanishes, kappa=(partial_3 xi_1,partial_3 xi_2,0), d=partial_1 xi_1+partial_2 xi_2; d²/2 is bounded by the squares of the two distinct diagonal entries. The curvature entries are disjoint from them. Also a² d²=(xi.grad a)², so the divergence part is tied to longitudinal amplitude gradient. D_b distinguishes bending/dilatation of vortex lines from other angular gradients, e.g. transverse twist.
Define U_b=int a²(|w_perp|²+2w_parallel²), and signed c_b=P_h/sqrt(U_b D_b), zero if denominator zero. Weighted Cauchy yields |c_b|<=1, exactly P_h=c_b sqrt(U_b D_b). All terms are actual vector fields, not just radial spectra; [D_b]=[X_h]=L/T², [U_b]=L^5/T^4, [P_h]=L³/T³. There is no claim of a universal sign for c_b.

## New combined P0 gate and record exposure
For V=X_h-Y_h²/e, sigma=V/X_h, beta=D_b/X_h, f=X_h/X, use zero in degenerate cases. Prior centered Fourier bound 979bbf6 gives ||w||inf<=C(Y_h V)^(1/4); U_b<=2||w||inf²Y_h. Therefore
    H_+ <= C_b Y_h^(3/4) X_h^(3/4) sigma^(1/4) beta^(1/2) (c_b)_+.
Combine with prior H_+<=min(a_S,C_H sigma^(3/4))Y_h^(3/4)X_h^(3/4). Let
    g=min(a_S^4,C_H^4 sigma³,C_b^4 sigma beta² (c_b)_+^4).
Exact pointwise H_+^4<=Y_h³ X_h³ g. All geometry factors dimensionless, nonnegative, bounded (constants dimensionless). Since X_h>=Y_h²/e and 1-sigma=Y_h²/(e X_h), the actual identity gives
    H_+/X <= f (eY_h)^(1/4)(1-sigma)^(1/4) g^(1/4).
This composes the orchestrator's current reserve gate, not a different postulate. On A={H>2nu X}, necessarily eY_h f^4 (1-sigma) g>(2nu)^4. In particular with the new term alone sigma(1-sigma)<=1/4 and the angular factor beta²(c_b)_+^4 can prevent activation at fixed reserve; neither its decay nor a uniform reserve is assumed.
Maximization over X of (Y_h³ f³ g)^(1/4) X^(3/4)-2nu X gives
    (H-2nu X)_+ <= 27/(2048 nu³) Y_h³ f³ g 1_A.
On final record ascents J_n, Yn<=Y<=2Yn, Yn=2^n Y0, dD=nu Y dt, previous signed clock requires at a hypothetical H1 blowup
    sum_n 1/(n+1) int_Jn (H-2nu X)_+/Y dt = infinity.
Thus necessarily
    sum_n Yn/(n+1) int_{J_n intersect A_n} f³ g dD = infinity,
where M_n=2K0(Yn/Y0)^(1/3)(n+1)^(2/3). In particular finiteness of the same sum with g replaced by sigma beta²(c_b)_+^4 excludes blowup. This retains both curvature and signed geometric alignment, and can be strictly smaller than the older radial-only bound; not a proved uniform time estimate.

## Actual directional evolution from full projected NS
Let Nmix=(v.grad)v+(v.grad)w+(w.grad)v. On fixed M, high vorticity satisfies
    (partial_t+w.grad)omega=(omega.grad)w+nu Delta omega+G,
    G=curl[P_{<M}((w.grad)w)-P_{>=M}Nmix].
This is exact: the curl removes the gradient pressure and the Leray projector only in the vorticity equation, and the low-output correction is retained. Write P_xi=I-xi tensor xi and D=partial_t+w.grad. On a>0,
    (D-nu Delta)a=a xi.S_w xi -nu a|grad xi|²+xi.G,
    (D-nu Delta)xi=P_xi((xi.grad)w)+2nu (grad log a.grad)xi
                        +nu |grad xi|² xi+P_xi G/a.
The magnitude equation has a genuine negative angular viscosity term. But the perpendicular strain term in the direction equation and G/a may regenerate geometry; no pointwise or integrated monotonicity of beta, sigma, c_b follows, and division by a is not made at zeros. In particular one cannot discard the projected low-output correction when deriving a time law for the geometry of w. This is the remaining actual vector-dynamical obligation.

## Exact adverse controls and execution
On normalized 2pi T3 (not R3), w0=(sin z,cos z,0) is curl eigenfield with eigenvalue +1, w=e^(-nu t)w0 exact unforced heat/NS with constant pressure. Then D_theta=X_h and D_b=0: direction changes transversely but no vortex-line bending/divergence and H=0. A second exact periodic solution uses the ABC eigenfield w0=(sin z+cos y,sin x+cos z,sin y+cos x), curl w0=w0, w=e^(-nu t)w0, pressure p=-|w|²/2 up to constant. Direction is time independent where nonzero; at (pi/2,0,0), w0=(1,2,0), (w0.grad)w0=(0,0,1), hence kappa=(0,0,1/5). Consequently D_b>0 and beta>0 constant in time; still H=0 by Beltrami and energy/enstrophy law. This excludes assuming universal decay of normalized angular/bending fractions from viscosity alone, not decay conditioned on positive H, and not a counterexample to R3 regularity. At cuts M<1 these periodic examples coincide with the high projection. No finite-energy R3 assertion about those exact periodic eigenfields.
Executed local exact Fraction checks on tangent-frame matrices with all six entries in {-1,0,1}, and all three velocity components in {-1,0,1}: 19683 cases, all D_b<=D_theta and (w1*b13+w2*b23-w3*d)^2<=(w1²+w2²+2w3²)(b13²+b23²+d²/2) checks passed; ABC point exact rational check gave (0,0,1/5). Algebra regression, not PDE certificate. No new DNS or archive reread; RECORD-BLOCK49 rechecked (same four job IDs 153350751997/153350979147/153350979170/153350979184 success); no exhaustive Actions list. Current main b1704342 read and preserved, including mixed-band audit; additive note only. No NHC or interval certificate. Next P0 priority: derive an actual time-integrated signed bending/alignment bound from the forced vector direction and strain evolution (or falsify a proposed bound on same trajectory); no further energy-only reformulations or duplicate DNS. Global R3 OPEN.
