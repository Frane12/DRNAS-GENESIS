# NS R3 Z-COLLAPSE07 — combined axial feeding and critical volume budget

Research-only sequel to #272–277 (dedicated #277 arithmetic CI 47560846939 succeeded). Classical unforced incompressible Navier–Stokes on R3, positive viscosity nu, smooth finite-energy H^s prefix with sufficient regularity for integrations (e.g. s>5/2, higher on interior times). No fixed vortex axis, no small initial-data assumption, no Planck cutoff, no claim of novelty or global proof. Main, native registry, proof memory and scheduler untouched.

## 1. Exact signed enstrophy identity

Let w=|omega|, xi=omega/w on w>0, S=(grad u+grad u^T)/2, sigma=xi^T S xi on w>0 and zero otherwise. Let Z=||omega||_2^2=||grad u||_2^2, G=||grad w||_2^2, Q=||grad omega||_2^2-G>=0, N=int sigma_- w^2>=0. Q is the directional diffusion contribution, expressible as int_(w>0) w^2 |grad xi|^2 (using the a.e. Sobolev chain rule). The exact balance is
    Z'/2 + nu G + nu Q + N = int sigma_+ w^2.
Incompressibility gives ||S||_2^2=Z/2 by integrating the cross term partial_i u_j partial_j u_i by parts. In particular ||sigma||_2<=sqrt(Z/2).

Choose measurable nonnegative cutoffs Lambda(t), k(t), with finite time integrals on each target finite interval. Set V(x,t)=(sigma-k)_+ 1_(w>Lambda), and define A=||V||_(3/2,infty) using the distribution quasi-norm sup_(a>0) a |{V>a}|^(2/3). On {w<=Lambda} use w^2<=Lambda w and Cauchy-Schwarz, and on {w>Lambda} use sigma_+<=k+V. Then
    Z'/2 + nu G + nu Q + N <= (Lambda/sqrt(2)+k) Z + int V w^2.
The cutoffs appear only in spatial estimates at each time, not in differentiated moving-domain terms.

## 2. Axial line budget

At each time choose a spatially constant unit vector e (it may vary measurably in time). Define
    B_e=esssup_(y in e-perp) int_R V(y+ze,t) dz,
    G_e=||partial_e w||_2^2.
For real f in H^1(R), |f(z)|^2 <= ||f||_2 ||f'||_2: write f(z)^2 as half the difference of the integrals of (f^2)' over the two half-lines, and apply Cauchy-Schwarz. The constant 1 is sharp by f(z)=exp(-|z|). Slice w on parallel lines and use Fubini and Cauchy-Schwarz across the transverse plane:
    int V w^2 <= B_e sqrt(Z G_e).
Complete the square to obtain
    Z'/2 + nu(G-G_e) + nu Q + N
        <= (Lambda/sqrt(2)+k+B_e^2/(4 nu)) Z.
This covers all line components of V, not just a single connected core. It does NOT allow choosing a spatially varying axis without derivative/Jacobian corrections. With Lambda=k=0 and fixed e=z, the axial Gronwall estimate is
    Z(t)<=Z(t0) exp[(1/(2nu)) int_(t0)^t B_z^2 ds].
Any finite integral of B_e^2 excludes a finite maximal H^1 time by the standard continuation theorem. More generally one may use the finite cutoffs in the preceding inequality. If V<=s(t) and each line parallel to e intersects its nonzero set in total length <=h(t), then B_e<=s h. If s<=C(T-t)^(-beta) and h<=C'(T-t)^alpha on a terminal interval, the axial criterion follows for alpha>beta-1/2. At alpha=beta-1/2 a logarithmic divergence is allowed, so the estimate does not close that regime.

## 3. Critical occupied volume budget and exact constant

For any f in H^1(R3), Hardy-Littlewood rearrangement and Polya-Szego give, writing f*, V* for symmetric decreasing rearrangements,
    int V f^2 <= int V* (|f|*)^2
               <= A (3/(4pi))^(2/3) int (|f|*)^2/|x|^2
               <= 4 A (3/(4pi))^(2/3) ||grad f||_2^2.
The last inequality is the 3D Hardy inequality (constant 4). Set C_H=4(3/(4pi))^(2/3), and P=nu^(-3/2) sup_(a>0) a^(3/2) |{w>Lambda,sigma>k+a}|. Since P=(A/nu)^(3/2) and C_H^(3/2)=6/pi, the condition P<=pi/6 absorbs the potential:
    Z'/2 + (nu-C_H A)G + nu Q + N <= (Lambda/sqrt(2)+k) Z.
Lambda=k=0 makes the right side zero. For general cutoffs the right side has integrable coefficient by hypothesis. This is a sufficient criterion, not the physically sharp threshold for a restricted class of NS strains. Rational safe condition A<=5nu/8 follows using pi>3; A=2nu/3 is above this form-bound threshold since pi<22/7. None of the inequalities require radial symmetry of actual fluid: rearrangement is a scalar estimate on each slice.

In particular, for a given a>0, if the positive stretching set {w>Lambda,sigma>k+a} has measurable projection onto e-perp of area P_a and maximal total occupied axial length h_a, then its volume is <= P_a h_a by Fubini. A sufficient geometric condition at each good time is sup_a a^(3/2) P_a h_a <= pi nu^(3/2)/6. Both projection and total lengths include all components.

## 4. Hybrid continuation and necessary obstruction

Let bad={t:P(t)>pi/6}. At good times use the volume estimate, at bad times use the axial estimate, dropping only nonnegative terms. For all times on the smooth prefix,
    Z(t)<= Z(t0) exp[int_(t0)^t (sqrt(2)Lambda+2k + 1_bad B_e^2/(2nu)) ds].
Interpret the last term as zero on good times even if B_e is infinite there. Thus for any such measurable cutoffs and axis choices, integrability of B_e^2 restricted to bad times suffices for continuation. This follows from kinetic energy, bounded H1 on the prefix, and standard local H1 existence/uniqueness with lifespan depending on the H1 norm and viscosity, not on higher derivatives. It applies to actual full PDE solutions, not independently evolving pieces of velocity. In particular any finite maximal smooth time requires int_(bad intersect (t0,T)) B_e^2 ds=infinity for EVERY admissible integrable cutoff and axis choice. This says exactly what must be excluded, but does not itself exclude it. On a given time interval, two criteria can complement each other; no claim that either is necessary pointwise for regularity.

## 5. NEMESIS: instantaneous counterdata and critical energy-only path

Let Lx=(-x/2-y,x-y/2,z), so div Lx=0, curl Lx=2 e_z and sigma=1. Choose a smooth radial cutoff chi equal to 1 in the unit ball and zero outside radius 2. The compact smooth solenoidal field U=curl[chi (Lx cross x)/3] equals Lx in the ball: curl of Lx cross x=3Lx by homogeneity and div Lx=0. Let a>0 and u_h=(a nu/h) U(x/h). Then E(h)=(a nu)^2 h A0 with A0=||U||_2^2/2>0; Z(h)=(a nu)^2 D0/h with D0=||grad U||_2^2>0. In B(0,h), w=2a nu/h^2 and sigma=a nu/h^2. For any fixed finite Lambda,k, as h shrinks the hot positive stretching set includes this ball at a level at least a nu/(4h^2). Hence P>= (4pi/3)(a/4)^(3/2), and B_e>=a nu/h for any e, for all sufficiently small h. These lower bounds are valid using an open neighborhood of axial lines near the center (or the limit of such lines for the essential supremum). Choose a large enough to violate the volume threshold. All widths and E(h) can be arbitrarily small. This is genuine admissible smooth initial data; it is not a singular trajectory.

For an assigned path h(t)^2=2nu D0/A0 (T-t) the same fields satisfy the exact unforced global kinetic energy equality E'=-nu Z. Both the positive-stretch volume lower bound and logarithmically divergent axial square integral persist for sufficiently small h at fixed Lambda,k. This path is NOT a Navier–Stokes solution: at the origin the curl equation requires d_t log w=a nu/h^2, while the assigned path gives 2nu D0/(A0 h^2). Choose a != 2D0/A0 in addition to the earlier large-amplitude condition. Diffusion and advection vanish at the origin. No pressure cancels the nonzero curl residual. Therefore size collapse and energy balance alone cannot imply either of our gates. This negative control is not a counterexample to global regularity, or to every possible eventual depletion hypothesis.

## 6. Scope and reproducibility

The underlying strain and geometric regularity literature is extensive (e.g. Huang & Ji, 2021, doi:10.1007/s40840-020-01066-8, and classical enstrophy and direction-of-vorticity criteria). No novelty claim. Local exact BigInt replay passed 1875 piecewise-linear profiles, 60000 weighted axial inequalities, 22984 Young-square comparisons, 1089 integrability exponent comparisons, 4096 elementary scaling comparisons, and two rational threshold controls. These finite arithmetic checks do not prove the continuum argument or certify a PDE trajectory. Dedicated CI requested; native CORE NOT_RUN, independent analytic review PENDING, universal regularity UNKNOWN. Next open target: bound the hybrid bad-time axial budget using the full dynamics, including nonlocal stretching and direction changes; energy-only and single-axis geometric arguments cannot be silently promoted. Main and admission gates unchanged.
