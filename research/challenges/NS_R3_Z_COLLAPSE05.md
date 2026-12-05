# NS R3 Z-COLLAPSE05 — critical core exclusion and multiscale halo obstruction

Research-only sequel to #275 (dedicated arithmetic CI success 47559722068) and #272–274. Domain classical unforced incompressible NS on R3, nu>0, smooth finite-energy H^s prefix. Apply Seregin's strong L3 blowup theorem in its stated data class (smooth compact divergence-free initial data, or applicable short-time regular Leray-Hopf framework with verified hypotheses). No claim of global proof or novelty; no assumption of fixed axis or self-similarity. Main, registry, scheduler, and proof memory untouched.

## 1. Truncated vorticity to critical velocity estimate without an L1 vorticity hypothesis

On a smooth slice put U=||u||_2, omega=curl u, Lambda>0, H=||omega 1_(|omega|>Lambda)||_(3/2). H is finite on a smooth H^1 slice since int_(|omega|>Lambda)|omega|^(3/2) <= Lambda^(-1/2)||omega||_2^2. Then
    ||u||_3 <= C (U^(4/5) Lambda^(1/5) + H).
Proof: if U=0 the claim is trivial. Let G_s be the heat kernel for Laplacian, R>0, K_R the curl convolution kernel int_0^(R^2) curl G_s ds (matrix kernel on vectors). Since -Delta u=curl omega for divergence-free u,
    u=G_(R^2)*u+K_R*omega.
Split the last term into high amplitude v_h=K_R*(omega 1_(|omega|>Lambda)) and low amplitude v_l. Heat kernel scaling gives ||K_R||_1<=CR and ||K_R||_(6/5)<=C R^(1/2) by integrating ||grad G_s||_p<=C_p s^(-1/2-(3/2)(1-1/p)). The pointwise bound |K_R(x)|<=C|x|^-2 follows from the same Gaussian formula integrated over s up to infinity, so Hardy–Littlewood–Sobolev gives ||v_h||_3<=C H. Young gives ||v_h||_2<=C R^(1/2)H and ||G_(R^2)*u||_3<=C R^(-1/2)U. Therefore ||v_l||_infinity<=CR Lambda, ||v_l||_2<=2U+C R^(1/2)H. By interpolation,
    ||u||_3 <= C [R^(-1/2)U+H+(R Lambda)^(1/3)(U+R^(1/2)H)^(2/3)].
Choose R=(U/Lambda)^(2/5). The mixed term is bounded by C (U^(4/5) Lambda^(1/5))^(1/3) H^(2/3) <= C(U^(4/5) Lambda^(1/5)+H), giving the estimate. Constants universal, not optimized. All operators used on actual velocity/vorticity of the slice; the amplitude-split components need not themselves be divergence-free.

Seregin (Commun. Math. Phys. 312, 833–845, 2012, DOI 10.1007/s00220-011-1391-x, https://arxiv.org/abs/1104.3615) proves ||u(t)||_3 -> infinity as t approaches a finite potential blowup time in the stated class. Energy bounds U, so for each fixed Lambda>0,
    lim_(t->T) int_(|omega|>Lambda)|omega|^(3/2) dx = infinity.
This is a conditional deduction from the established endpoint blowup theorem, not an unconditional bound.

## 2. Finite critical cores excluded, critical halo required

Let M=||omega||_infinity, ell=sqrt(nu/M) when M>0. For any measurable moving set C_t with |C_t| <= K ell^3 for fixed finite K,
    int_(C_t intersect {|omega|>Lambda}) |omega|^(3/2) dx <= K nu^(3/2).
Thus at a hypothetical blowup the complementary truncated critical mass must diverge as t->T, for EVERY such choice of C_t. This includes a bounded number of balls of radius at most A ell, but also arbitrary-shaped sets with that volume. If along even one sequence t_j->T the complementary critical mass remains bounded and the core volume bound holds, blowup is impossible by Section 1. This rules out isolated finite critical-core collapse with a bounded critical exterior; it does not exclude multiscale halos at the same spatial point, larger anisotropic volumes, or multiple scales.

For mu(s)=|{|omega|>s}| and D(s)=s^(3/2)mu(s), layer cake is
    int_(|omega|>Lambda)|omega|^(3/2) = D(Lambda) + (3/2)int_Lambda^M D(s) ds/s.
Uniform D(s)<=C nu^(3/2) alone permits logarithmic growth. A uniform integrable logarithmic envelope (e.g. C nu^(3/2)/(1+log(s/Lambda))^(1+epsilon), epsilon>0) would exclude blowup. Deriving that from dynamics remains open.

## 3. NEMESIS: smooth multiscale halo with exact global energy balance but not momentum

Take a fixed smooth radial cutoff chi, equal to 1 on r<=1 and 0 on r>=2. For h in (0,1] define W_h(x)=chi(r)*(-y,x,0)/(h^2+r^2). This is smooth, compactly supported, and divergence-free. In r<=1, its curl is
    2*(xz,yz,h^2+z^2)/(h^2+r^2)^2.
For u=a W_h, a>0, on h<=r<=1 and |z|>=r/2, omega_z>=a/(8r^2). On h<=r<=1 and sqrt(x^2+y^2)>=r/2, |u|>=a/(4r). Integrating on the respective fixed solid-angle regions gives lower bounds proportional to a^(3/2) log(1/h) for the critical vorticity mass (also after any fixed positive threshold, by restricting to a smaller fixed outer radius if a is bounded below) and a^3 log(1/h) for ||u||_3^3. Pointwise |curl W_h|<=C/(h^2+r^2) on its support, so D(s)<=C a^(3/2) uniformly. M is comparable to a/h^2. These bounds require no assertion about the actual maximum location.

Write A(h)=||W_h||_2^2/2, B(h)=||grad W_h||_2^2. Radial integration gives 0<c<=A(h)<=C, |A'(h)|<=C (bound by C h int_0^2 r^4/(h^2+r^2)^3 dr), B(h)<=C/h (bound by C int_0^2 r^2/(h^2+r^2)^2 dr). Choose h(t)^2=kappa(T-t), kappa>0, on a terminal interval with h<=1. Set E(t)=E(t0) exp(-nu int_(t0)^t B(h(s))/A(h(s)) ds), a(t)=sqrt(E(t)/A(h(t))). Since int ds/h(s)<infinity, a remains bounded above and below by positive constants. Then u(t)=a(t)W_h(t) satisfies EXACT global kinetic-energy equality E'=-nu||grad u||_2^2; its critical halo still diverges. This is a prescribed kinematic family, not a solution of full momentum. At the origin, advection and stretching in the vorticity equation vanish, omega_z=2a/h^2 and Delta omega_z=-20a/h^4. Since a'/a=O(1/h), the actual time derivative of the prescribed family is 2a'/h^2+2a kappa/h^4>0 near T, incompatible with negative nu Delta omega_z. The curl residual cannot be canceled by pressure. This demonstrates that the energy equality and critical volume scaling of level sets do not suffice to bound the halo, not that any NS solution blows up.

## 4. Replay and admission

Local Python/SymPy replay executed: divergence, curl, origin stretching and diffusion identities, heat/interpolation exponents, 3185 rational annular parameter pairs (6370 lower-bound comparisons) PASS. Finite algebra is not a continuum theorem checker. Native CORE NOT_RUN, independent analytic review PENDING, universal regularity UNKNOWN. Dedicated CI requested. Next target: dynamical depletion of the logarithmic halo or a critical-space bound from full momentum/vorticity. Connect to #269 near-high pressure and #274 alignment only with verified same-solution identities; do not identify velocity and vorticity bands without proof.
