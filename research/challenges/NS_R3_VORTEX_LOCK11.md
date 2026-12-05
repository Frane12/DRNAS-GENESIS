# NS R3 VORTEX-LOCK11 — exterior persistence and integrated momentum compatibility

Research-only successor to LOCK10 #243 exact head b1613e01c2ec4bb30d64f772826e15c1b0b42603. LOCK10 arithmetic CI 47500197821 succeeded. Unforced incompressible R3, constant nu>0, smooth finite-energy prefix on [0,T), nonzero smooth decaying initial data, standard suitable extension to terminal cylinders, normalized Poisson pressure. The results below use established regularity and uniqueness theorems; no claim of novelty or global regularity.

## Exterior non-extinction at a finite terminal time

Ordinary energy and Gagliardo-Nirenberg imply int_0^T ||u||_3^3 dt finite, hence int_0^T ||p||_(3/2)^(3/2) dt finite by the pressure Riesz-transform estimate. Normalize nu=1. For a fixed sufficiently short cylinder radius rho>0 and all centers sufficiently far from the origin, the scaled integral of |u|^3+|p|^(3/2) in the backward cylinder ending at T is smaller than the CKN velocity-pressure epsilon threshold. Theorem 5 of Quantitative partial regularity of the Navier-Stokes equations and applications (2024), doi:10.1016/j.aim.2024.109654, supplies uniform spatial derivative estimates and continuity through the terminal time on smaller cylinders. In particular u, grad u, omega are uniformly bounded on a common exterior late-time slab, and the classical exterior trace of omega is well defined by regularity (or spatial derivative convergence from continuity of u and uniform higher derivative bounds). The argument is uniform over exterior centers, not just almost every center.

Suppose omega(T) vanishes outside some ball. Enlarge the ball to include the possibly nonregular interior. The vorticity equation gives
 |omega_t-nu Delta omega| <= ||u||_infty |grad omega|+||grad u||_infty |omega|
 pointwise with exterior uniform coefficients. After reversing time and normalizing viscosity, exterior backward uniqueness of Escauriaza, Seregin and Sverak, Arch. Rational Mech. Anal. 169 (2003) 147–157, doi:10.1007/s00205-003-0263-8, Theorem 1 and vector-valued extension, forces omega=0 on the exterior backward slab. For any t0>0 the exterior coefficient bounds extend to [t0,T) by the assumed smooth H^m prefix bounds on compact subintervals; one can use backward uniqueness over that interval as well. At each positive time spatial analyticity of the strong NS velocity (standard parabolic analyticity; e.g. Joint space-time analyticity of mild solutions, J. Math. Anal. Appl. 2022, ScienceDirect PII S0022247X22004425) extends zero vorticity from the exterior open set to all R3. A curl-free divergence-free L2 velocity is zero by Plancherel. Taking t0 down to zero contradicts nonzero data. The cited backward uniqueness theorem text was retrieved; web PDF screenshot was attempted but unavailable.

Consequently, for every fixed R the terminal vorticity is nonzero somewhere in the regular exterior beyond max(R,R_regular). There is a compact ball there with positive terminal kinetic energy, hence liminf_{t up T} int_{|x|>R}|u(t)|^2 dx>0. This floor depends on R, T and the solution and is not an explicit uniform quantitative lower bound in terms of E0. In particular lim_{t up T} E(t)>0. It excludes total finite-time kinetic energy extinction, not partial concentration with nonzero exterior fluid. The proof does not assume regularity inside the possibly singular compact set. It does not show the core is regular. With E'=-2nu Z, the log-energy clock int 2nu Z/E dt stays finite for finite T for nonzero data, but critical EZ/nu^4 can still grow with Z.

## Direct full-momentum compatibility and anisotropic stress

For initial Schwartz solenoidal u0 (more generally u0 L2 with integrable first absolute moment and u0 L1), use the Fourier transform convention hat f(xi)=int exp(-i xi.x) f(x) dx. Define K_ij=int x_j u0_i dx and A(t)=int_0^t int u(x,s) tensor u(x,s) dx ds. K is skew-symmetric and int u0=0: expand the initial divergence-free Fourier relation at xi=0 to first and second order. A is real symmetric positive semidefinite; it has a finite limit A(T) by the global energy bound. This is a spacetime integrated stress, not a local vortex diagnostic.

For k>0, n a unit vector, P_n=I-n tensor n, the projected momentum equation and Duhamel give
 hat u(t,k n)=exp(-nu t k^2)hat u0(k n) - i k int_0^t exp(-nu(t-s)k^2) P_n hat(u tensor u)(s,k n)n ds.
 Therefore uniformly in n and 0<=t<T,
 hat u(t,k n)/(-i k) = K n + P_n A(t)n + o(1) as k down 0.
The error is uniform because int_0^T int |u|^2 is finite, and |exp(-i k n.x)-1|<=min(2,k|x|) gives dominated convergence for the integrated stress (no finite first stress moment required). The initial Taylor remainder is uniform in n. The mild formula is interpreted using the continuous representative away from frequency zero and Plancherel. Taking A_dev=A-tr(A)I/3, the exact spherical average is
 (1/4pi) int_{S2}|K n+P_n A n|^2 dOmega = |K|_F^2/3+|A_dev|_F^2/5.
Proof: int n_i n_j /4pi = delta_ij/3 and fourth moment is the sum of three delta products divided by 15. The skew-symmetric/symmetric cross term integrates to zero, and (Kn).n=0. This identity is independent of viscosity.

It follows directly from momentum that if K!=0 OR A_dev(T)!=0, there is a small positive frequency interval whose integrated velocity energy stays uniformly positive for late times. For example let b=|K|^2/3+|A_dev(T)|^2/5>0; for t sufficiently late and all 0<k<kappa the sphere average of |hat u(t,kn)|^2/k^2 is at least b/4. By Plancherel E(t)>= b kappa^5/(80 pi^2), with the Fourier convention above. The radius kappa depends on the uniform remainder, and no explicit datum-only estimate for it is given here. This separate argument does not invoke backward uniqueness but is restricted to b>0.

If at some t>0 the velocity is compactly supported, or more generally integrable with a finite absolute first moment, its low-frequency linear coefficient must be a skew matrix K(t). Then the displayed expansion and angular identity applied to K(t)-K imply A_dev(t)=0 and K(t)=K. Thus nonzero accumulated anisotropic stress enforces a nontrivial low-frequency compatibility obstruction to exact compact localization. No pointwise far-field asymptotic is asserted. Spatial analyticity already excludes compact support of nontrivial strong solutions at positive times; this is a direct quantitative algebraic witness using full momentum, not a replacement for that general theorem.

## Exact LOCK10 countercontrol obstruction

For the compact polynomial prototype w=curl((1-r^2)_+^5 (zy,-zx,0)), with either overall sign, integrate the stress exactly over the unit ball (entries divided by pi):
 C11=C22=524288/334639305, C33=4194304/1003917915, Cij=0 for i!=j.
 C33-C11=524288/200783583>0; initial first moment K is zero. Its anisotropic stress is fixed in direction.
For the contracting LOCK10 family u=A_amp nu/ell(t) w(x/ell(t)), int u tensor u = A_amp^2 nu^2 ell(t) C. Thus A_dev(t) is a positive scalar times C_dev for every t>0, incompatible with its compact support and vanishing first moment. This is an independent full momentum contradiction, beyond the exterior pressure quadrupole. It holds for the C3 prototype through the mild equation if it were a solution, and for sufficiently close smooth compact approximants by continuity of stress anisotropy. It is not a PDE trajectory and not a universal bound on the signed core feed.

## Open frontier

An actual possible singularity could sit above a nonzero, regular exterior background; the backward uniqueness consequence and low-frequency memory do not prevent such localized concentration. Must derive the missing uniform signed feeding bound from LOCK10 for every potential singular center, not infer it from the exterior energy floor. In particular cannot subtract arbitrary smooth background and apply unforced backward uniqueness to the remainder: the remainder generally satisfies a perturbed equation. Next step: isolate the critical core/background interaction using the full momentum equation and pressure, not assume all singular profiles have a fixed axis or vanish globally. Global regularity UNKNOWN.

## Evidence

Local Python/SymPy/Fraction run: 512 exact angular-moment fixtures for general skew and symmetric trace-free matrices; exact prototype stress, symmetry, first moment, energy agreement and two independent axisymmetric integral comparisons. Source SHA256 c4e4544af290a562b5502f6cef34425f4945148b3e475dc7c12fe5bbe18becc6, Git blob b1351f3f149b900817d5558bfd73daf24205322c. These are arithmetic checks of identities and integrals, not an independent mathematical audit, NS trajectory or native CORE decision. PR-only reproducibility CI; no main, registry, scheduler, prior certificate or proof-memory changes. Independent analytic review pending.
