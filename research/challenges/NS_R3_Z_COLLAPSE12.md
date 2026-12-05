# NS R3 Z-COLLAPSE12 — exact angular-shape threshold and ellipsoidal self-attenuation

Research-only sequel to #282, dedicated symbolic CI 47564460754 successful. Actual classical incompressible unforced NS on R3, positive viscosity. All explicit initial fields below are smooth, compactly supported, and divergence-free, hence admit a smooth local solution. No claim of novelty or global regularity; main, native registry, proof memory, scheduler unchanged.

## 1. Shape-parametrized pure-swirl class

Write r=|x| and mu=z/r for r>0. Let a>0, h(mu)>0 smooth and even on [-1,1], bounded above and below by positive constants. Let f(s) be any smooth radial profile identically 1 on [0,1] and 0 for s above a finite positive constant. Define
    u_h(x)=a f(r/h(mu))(-y,x,0).
The field is smooth at the origin since the envelope is constant on a ball. It is also smooth elsewhere, compact, axisymmetric, and solenoidal (the envelope is invariant under azimuthal rotation). The local germ on the inner ball is rigid rotation, regardless of h and the radial transition. The term "shape" here refers to a level surface of the chosen envelope, not a material vortex tube or a time-dependent support of an NS solution.

The pressure p solves -Delta p=partial_i partial_j(u_i u_j) with the decaying normalization. Let H_zz=partial_zz p(0). For constant h=h0, #282 derived H_zz=2a^2/5: q=tr(grad u)^2=-2a^2 F^2-2a^2 r F F'(1-mu^2) for F(r)=f(r/h0), the local isotropic term is 2a^2/3, and the spherical average of (3mu^2-1)(1-mu^2) is -4/15. The resulting deviatoric correction is (8a^2/15) int_0^infty F F' dr=-4a^2/15.

For the difference between h and the constant h0, the tensor source u_h tensor u_h - u_h0 tensor u_h0 vanishes in a neighborhood of the origin. No singular contact term remains in the difference. Integrate by parts twice onto the Newton potential's Hessian, or use its distributional derivatives away from zero. For v orthogonal to the radial direction n and to e_z, the fourth derivative of N=1/(4pi r) obeys
    D^4 N[e_z,e_z,v,v]=(3-15 mu^2)|v|^2/(4pi r^5).
Here v is the azimuthal velocity and |v|^2=a^2 r^2(1-mu^2) f(r/h)^2. The radial measure reduces the difference to dr/r. For any positive h,h0, exactly
    int_0^infty [f(r/h)^2 - f(r/h0)^2] dr/r = log(h/h0).
This follows from a lower cutoff epsilon and substitution of each scale, then sending epsilon to zero using f=1 near zero; the large-radius integrals terminate. Thus
    H_zz/a^2 = 2/5 + int_0^1 W(mu) log(h(mu)/h0) dmu,
    W(mu)=(1-mu^2)(3-15mu^2) = d/dmu [3mu(1-mu^2)^2].
Since int_0^1 W=0, the arbitrary reference h0 cancels. Equivalently
    H_zz/a^2 = 2/5 - 3 int_0^1 mu(1-mu^2)^2 (log h)' dmu.
The formula is independent of the radial transition profile and is a signed angular-shape criterion. It is a calculation at one initial slice only, not a closure of the pressure dynamics on future slices.

## 2. Actual central second derivative

At t=0 the local strain S is identically zero, omega=2a e_z on the inner ball, and u(0)=0. The vorticity equation gives partial_t omega=0 identically on this ball. The full strain equation gives S_t(0)=diag(a^2,a^2,0)-Hess p(0). Rotational symmetry and trace Hess p=2a^2 give S_t=diag(H_zz/2,H_zz/2,-H_zz). Differentiate the full vorticity equation at the origin at t=0; the advection terms and Delta omega_t vanish for the flat initial germ, giving omega_tt=S_t omega=-2a H_zz e_z. Therefore
    |omega(0,t)|=2a-a H_zz t^2+o(t^2).
Even h ensures inversion symmetry and hence the origin remains a material point by uniqueness. A positive H_zz implies initial central attenuation for sufficiently small positive time; a negative H_zz implies initial central amplification. The zero case only settles the second derivative, not higher orders. This is not a statement about global maximum vorticity or eventual singularity.

## 3. Ellipsoidal positive result

Take h(mu)=R/[1+(k-1)mu^2]^(1/2), k=R^2/H^2>0 (H axial, R transverse envelope scale). Substituting (log h)'=-(k-1)mu/[1+(k-1)mu^2], and 2/5=3 int_0^1 mu^2(1-mu^2) dmu, yields
    H_zz/a^2 = 3 k int_0^1 mu^2(1-mu^2)/[1+(k-1)mu^2] dmu.
This is strictly positive for every finite k>0. The integrand is bounded by 3(1-mu^2), increases strictly in k for 0<mu<1, and its limits are 0 as k->0 and 3(1-mu^2) as k->infinity, almost everywhere. Dominated convergence gives H_zz/a^2->0 and ->2 respectively. Thus flattening the initial ellipsoidal envelope increases the central second-order attenuation coefficient; this is a comparison of different initial data, not a temporal monotonicity result or a universal lower bound. At k=1 recover 2/5.

## 4. NEMESIS: smooth single-axis pure-swirl angular counterdata

Take h(mu)=h0 exp(c mu^2) for any real c. This still satisfies all the smoothness, compactness, and solenoidal requirements. The angular integral int_0^1 W(mu)mu^2 dmu=-16/35 gives exactly
    H_zz/a^2 = 2/5 - 16c/35.
Consequently
    partial_tt |omega|(0,0)=a^3(-4/5+32c/35).
The sign reverses at c=7/8: initial central attenuation for c<7/8, zero second derivative at equality, initial central amplification for c>7/8. No additional velocity field is imposed, no external force, and no disconnected remote swirl need be added. Do not equate the envelope with a rigorously defined single connected vortex tube. For example c=1 gives omega_tt magnitude derivative 4a^3/35>0. This disproves universal second-order central attenuation for the whole pure-swirl flat-core class. It does NOT disprove eventual dynamical collapse of all potentially singular trajectories; the solution is initially smooth and the calculation is only local in time. Section 4 of #282 still implies initial global enstrophy decreases for every such pure-swirl datum, even when central intensity subsequently grows.

Under h->epsilon h with fixed shape and a=b nu/epsilon^2, energy is a shape-dependent positive constant times b^2 nu^2 epsilon. Thus geometric smallness and small energy alone do not eliminate the adverse sign. Full dynamical evolution of the shape, multiple centers, induced meridional velocity and non-axisymmetry are not controlled. The next open proof obligation is a time-integrated signed pressure/strain estimate for the actual solution; no global UNSAT from these local identities.

## 5. Replay and admission

The attached script was run locally in Python/SymPy: exact derivative kernel, angular integration, ellipsoidal identity/derivative and threshold 7/8 verified; 33792 rational ellipsoidal integrand fixtures and 2080 rational angular-shape threshold fixtures passed. CI requested for reproducibility. These are symbolic and finite rational checks, not PDE time integration or independent continuum theorem certification. Native CORE NOT_RUN, independent continuum review PENDING, universal regularity UNKNOWN. Context: Buaria & Pumir, J. Fluid Mech. 973 A23 (2023), doi:10.1017/jfm.2023.786, for pressure Hessian and vortex-stretching dynamics; no novelty claim or inference of universal sign from conditional statistics.
