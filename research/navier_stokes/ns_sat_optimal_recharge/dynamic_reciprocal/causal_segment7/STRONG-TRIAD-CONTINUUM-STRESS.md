# Strong effective helical triads: adversarial continuum stress test

24 December 2026. A true R^3 family, with fixed initial kinetic energy and fixed positive physical viscosity. Tests the actual remainder of ACTIVE-HELICAL-TRIAD-EFFECTIVE-AMPLITUDE.md, not the previously closed sectors. The result is a **counterexample to immediate universal suppression of that remainder and to an energy-only uniform record-action bound**, NOT a counterexample to global regularity or to a bound with constants depending on full initial data.

## 1. Construct an exact positive seed, then a smooth finite-energy 3D field

Take a=(1,0,0), b=(0,2,0), c=(-1,-2,0), with a+b+c=0. Transverse complex coefficients U_a=e3, U_b=e1, U_c=i e3, and conjugate coefficients at negative wavevectors. In the exact projected advection contraction

 Re[-i |a|^2 (c dot U_b)(U_a dot U_c)],

the six ordered permutations of the positive triad contribute, respectively, -1,0,0,0,0,+5, in lexicographic a,b,c index order. Total=+4; the negative triad gives +4. Verified by exact integer complex arithmetic. All other cubic terms on this isolated six-mode support vanish. The pressure projection has not been dropped from the equation: it drops only when paired with its solenoidal receiving coefficient.

Now replace each discrete Fourier coefficient with a compact smooth packet on R^3. Choose a real, even, nonnegative smooth bump phi on a unit ball, positive near zero. For small delta>0 put

 hat U_0(k)=sum_{j in {+/-a,+/-b,+/-c}} Leray_k U_j phi((k-j)/delta).

All six supports are disjoint, avoid zero, and only the positive and negative triad neighborhoods can participate in the cubic integral. Reality and exact divergence freedom are automatic. The nonzero support has open 3D neighborhoods; this is a genuinely spatial 3D, Schwartz, finite-energy velocity field, not a periodic invariant plane extended to R^3.

Because the projected advection coefficient is continuous near the six centers, after division by delta^6 the exact signed P(U_0) tends to a strictly positive constant: the coefficient sum 8 times the common positive integral phi(x)phi(y)phi(-x-y) dx dy times the Fourier convention constant. Thus sufficiently small fixed delta gives P(U_0)>0. Normalize U_0 by a positive constant so that total initial energy is any prescribed E_*>0. The sign of P is unchanged. Choose this one seed once.

## 2. Positive production on a genuine time interval of the full equations

Fix the physical viscosity nu>0. For concentration parameter lambda->infinity let mu_lambda=nu lambda^(-1/2), and solve the full incompressible R^3 NS equation for V_lambda(s,y) with viscosity mu_lambda and the same U_0. Let V_0 denote the short-time classical Euler solution for U_0 (only a mathematical comparison for uniform estimates, NOT the physical fluid being asserted regular).

Choose m>=8. Standard Sobolev local existence and the H^m energy estimate, with the nonnegative viscous term retained,

 d||V_lambda||_(H^m)/ds <= C_m ||V_lambda||_(H^m)^2,

give a common smooth time interval [0,S] and norm bound for all sufficiently large lambda, independent of mu_lambda in [0,nu]. For clarity, the estimate follows by differentiating the advective equation, cancellation of U dot grad on each differentiated field, the usual Sobolev product bound and divergence-free projection. The standard local construction by Fourier truncation and the uniform estimate also applies at viscosity zero. Shrink S>0 once, using continuity of P at U_0 and a uniform bound of the time derivative in H^(m-2), to ensure P(V_lambda)>p_*>0 on [0,S]. Since ||Delta V_lambda||^2 is uniformly bounded, for large lambda

 P(V_lambda)-mu_lambda||Delta V_lambda||^2 >= p_*/2>0.

Every instant on this interval is a true positive enstrophy record (Z' = 2H>0). No time of future turnover is assumed.

The same uniform estimates imply V_lambda -> V_0 in C([0,S];H^(m-2)). One can check this directly by subtracting the Euler equation: the difference equation projected onto solenoidal fields has advection by V_lambda, the difference advecting V_0, viscosity mu_lambda Delta of the difference, and forcing mu_lambda Delta V_0. H^(m-2) energy followed by Gronwall gives convergence of order O(mu_lambda) on this interval.

Return to physical variables at fixed viscosity nu:

 u_lambda(t,x)=lambda^(3/2) V_lambda(lambda^(5/2)t,lambda x),
 p_lambda(t,x)=lambda^3 p_(V_lambda)(lambda^(5/2)t,lambda x).

This is exactly the original full 3D NS equation, not an Euler approximation to it or a PDE with missing generated modes. All pressure, rotation, deformation, transfer, and heat operate. T_lambda=S lambda^(-5/2)>0 is its actual observed short record interval. E_lambda(0)=E_* for every lambda and the physical viscosity is the same nu. Scaling gives

 Z_lambda=lambda^2 Z_V,   P_lambda=lambda^(9/2) P_V,
 D_lambda=nu lambda^4 ||Delta V||^2,
 H_lambda=lambda^(9/2)[P_V-mu_lambda||Delta V||^2].

In particular H_lambda>0, and D_lambda/P_lambda=O(lambda^(-1/2)) uniformly on this finite physical time interval. No immediate universally dominant self-brake is possible, even at prescribed E_* and nu.

## 3. Check that the actual previously unbounded triad sector is involved

Fix the reference constants k0,k1,kappa>0 of the preceding two direct-record partitions once for the family (do not adapt them to exclude the example). The ratios M_lambda/Z_lambda(0), E_*/E_lambda(t) and L_lambda are uniformly bounded on the above short intervals. The low-touch radius r0 is bounded in physical frequency, hence r0/lambda ->0 in seed frequency. Let v_lambda be the actual high part of u_lambda. In rescaled variables it tends to V_0 in H^(m-2) uniformly: the part omitted by the shrinking seed-frequency-radius tends to zero (uniformly by compactness of the Euler path and convergence). Consequently E_v stays positive and comparable to E_*; R from the earlier receiving mask is bounded in physical frequency too.

In each nonzero limiting triad of seed frequencies a',b',c' (here they need not be the original three centers; use the full evolved spectra), the physical frequencies grow like lambda. Both s1=(Z_v/(2E_v))^(1/2) and s2=(D_v/(2nu E_v))^(1/4) grow like lambda, with positive bounded rescaled factors. The previous receiving mask for rho>R requires both input radii >=min(s1(rho/R)^2,s2(rho/R)), which grows at least like lambda^2 for fixed nonzero seed receiving frequency. Thus none of these fixed nonzero limiting triads is selected by that prior mask when lambda is sufficiently large. Generated low seed modes (including their exact pressure projection) are not discarded: the argument is a limit of the complete integrals.

Further, B_v=||Lambda^(3/2)v_lambda||^2 scales like lambda^3, while sqrt(M D/nu) also scales like lambda^3. B_v of the nontrivial rescaled limit is bounded below for the short interval. Thus the effective weak-amplitude threshold alpha=kappa(1+L)sqrt(M D/nu)/B_v stays bounded. Helical projectors are invariant under positive dilation. In Fourier variables

 |k|^3 |hat u_(lambda,sigma)(k)| at k=lambda q
       =lambda^(3/2)|q|^3 |hat V_(lambda,sigma)(q)|.

The signed normalized triad gamma of the previous note depends on directions, helicity and phases, not the common wavevector dilation. For each nonzero limiting signed complete triad with gamma !=0 and all three coefficients nonzero, every effective amplitude |gamma| |k_i|^3 |hat u_i| therefore exceeds alpha as lambda grows. These are precisely the strong helical triads retained in the actual remainder P_R, not a guessed missing source.

The integral limit can be justified without assuming pointwise convergence of every Fourier coefficient at every time. From the H^(m-2) convergence take a subsequence converging a.e. in rescaled Fourier-space/time. Products in the full signed cubic form converge in L^1 of the two wavevectors and time, using convolution Young/Cauchy with one |k|hat V factor in L^1 and two in L^2 (uniform H^(m-2), m>=8). The analogous unsymmetrized receiving expression is controlled with three derivatives on the receiving coefficient and two undifferentiated factors; use the same Sobolev norms. Bounded masks and dominated convergence applied to the fixed limit integrands then give L^1_s convergence of all the selected cubic integrals to zero after division by lambda^(9/2). At zero limiting complete-triad integrand, the signed W contribution tends to zero regardless of the mask. For the further receiving-channel mask restricted to not-W, every fixed nonzero receiving and input frequency fails that mask regardless of gamma. Thus the full P_R(lambda)/lambda^(9/2) tends in L^1_s to P(V_0). The subsequence argument applies to every sequence and yields the corresponding L^1 limit. In particular P_R carries asymptotically the entire positive time-integrated signed production along this short actual NS trajectory. This avoids inferring physical feeding from an arbitrary algebraic tensor assignment.

## 4. Quantitative cumulative consequence and limits of the counterexample

Use the project's Z=||omega||^2, H=Z'/2 and J_r=int_A H^2/M^3 dt conventions. Our interval is all record times, so M=Z. Direct scaling,

 J_r^lambda(T_lambda)=lambda^(1/2) int_0^S
       [P(V_lambda)-mu_lambda||Delta V_lambda||^2]^2/Z_(V_lambda)^3 ds
       =lambda^(1/2)(j_*+o(1)),   j_*>0.

L_lambda(T_lambda)=log(Z_(V_lambda)(S)/Z_(U_0)) remains bounded and converges to the corresponding Euler log-record growth. Meanwhile the physical energy expenditure is

 E_* - E_lambda(T_lambda)=nu lambda^(-1/2) int_0^S Z_(V_lambda) ds
                        =O(lambda^(-1/2)).

This agrees with the exact positive record energy/action product law. It proves that there is no universal upper bound J_r<=C(E_*,nu)(1+L^2) uniform over **all initial data of a given energy**. It does NOT disprove the actual desired estimate with C(u_0,nu), because the concentrated initial fields are different for each lambda (their initial enstrophy and high Sobolev norms grow). The physical time interval shrinks; nothing here suggests infinitely many reactivations of one fixed datum or a singularity.

The data thus rule out shortcuts: one cannot eliminate strong effective trijades by a universal instantaneous sign/size argument, require an absolute fixed duration for overpowering them, or impose a fixed minimum energy loss per sufficiently intense brief episode across all initial fields. The correct remaining attack must couple successive strong episodes of the SAME solution and its available budgets, through the actual signed dynamical history. The global O(1+L^2) bound with datum-dependent constants remains open. This test preserves all earlier proved sectors and does not expend the same physical dissipation twice.
