# NS-SAT — exact continuum obstruction to a universal static optimality gap

24 Dec 2026. **Theorem (instantaneous static obstruction, not global regularity).** For every η0>0, ν*>0 and E*>0 there is a real smooth compactly supported solenoidal velocity u on R³, with E(u)=E*, such that for viscosity ν*, the full (untruncated) NS instantaneous quantities satisfy H(u)>0 and 0≤δ(u)<η0. In particular no positive universal static lower bound δ(u)≥c(E*,ν*)>0 is possible. This is a result about admissible initial data (and their local smooth trajectories); it does not assert δ=0 is attained, a dynamic persistence theorem, or anything about singularity. The construction follows the near-planar structure in the adversarial 16/32 rational Fourier searches, but the proof below is independent of optimization/numeric SAT.

Conventions: E=||u||²/2, Z=||ω||², a=−Δu, m=Z/(2E), c=a−mu, b=Leray(u×ω), B=||b||², L=ν||c−b/(2ν)||², δ=||b−2νc||²/B, P=<a,b>, D=ν||a||², H=P−D. On the torus use normalized means; on R³ integrals. Use ε for the small planar-velocity parameter, distinct from the fixed Fourier-scale parameter 1/N below.

## 1. A rigorously existing real eigenfunction with large relative spectral variance

Take an integer N≥16 and shear v(x,y)=(2ν0 N sin(Ny),0), ν0>0 fixed. On the torus, seek a passive-scalar real eigenfunction θ of
    (−Δ+(v·∇)/(2ν0)) θ = μ θ.
Write θ=Re[e^(ix) φ(Ny)], φ0=1. In Fourier series of Y=Ny the equation becomes
    (D+e J) φ = ℓ φ,
    D_n=n², e=1/N, Jφ_n=(φ_(n−1)−φ_(n+1))/2,
    μ=1+N² ℓ.
J is the real-coefficient skew multiplication i sin Y on complex functions, an operator of norm ≤1 on ℓ². Work in the real coefficient space; D=0 only on n=0. Let Q remove the zeroth coefficient, φ=1+ψ, Qψ=ψ. For real |ℓ|≤2e², the inverse on mean-zero modes
    Rℓ=(D_Q+e QJQ−ℓ)^{-1}
exists because ||D_Q^-1||≤1 and e+2e²≤.071 for e≤1/16, Neumann bound ||Rℓ||≤2. Then
    ψ=−e Rℓ QJ1,
    ℓ=G(ℓ)=e <1,Jψ>.
The map G takes real coefficient sequences to real and the interval [−2e²,2e²] into itself (|G|≤2e²); difference bound ≤4e² |ℓ1−ℓ2|<|ℓ1−ℓ2|. Thus a real fixed point/eigenvalue exists by contraction, with ||ψ||≤2e. No unproved eigenfunction or numerically projected finite matrix.

Moreover
    ||ψ+e J1|| ≤2 e(e+2e²) ≤(9/4)e²
since D_Q^-1 J1=J1, by resolvent identity. J1 has just modes ±1 and norm 1/√2. Therefore (|φ_1|²+|φ_−1|²)^(1/2) ≥ e/√2−(9/4)e² ≥ e/2 for e≤1/16. The solution ψ is H² by the inverse, and bootstrap in the elliptic scalar equation with smooth shear gives smooth periodic φ. Taking real θ is nonzero (Fourier x=±1), preserves eigenvalue μ. By integrating the eigenvalue equation against θ and using div v=0, μ=||∇θ||²/||θ||² ≥1, and from |ℓ|≤2/N², μ≤3.

Let X=|k|² with probability weights from θ Fourier energy. Then E[X]=μ. Both x signs carry the same n-distribution. The squared-frequency second moment obeys the rational bound
    E[X²] ≥ ((1+N²)²/(4N²))/(1+4/N²) ≥ N²/8 ≥32,
while 2 μ²≤18. Thus
    Vθ=||−Δθ||²/||θ||²−μ² > μ².
This explicit deterministic construction establishes relative variance rθ>1. No need infer a real eigenfunction from the numerical optimization.

## 2. A full real 2.5D family with strict positive H and δ→0

For ε>0 set uε=(ε v_x, ε v_y, θ), independent of z, viscosity νε=εν0. Divergence zero, real smooth zero-mean periodic velocity. This is NOT a finite Fourier Galerkin truncation. Since the planar shear has v·∇v=0, direct full nonlinear advection is vertical; its projection is already solenoidal:
    bε=(0,0,−ε v·∇θ)=(0,0,2εν0(−Δθ−μθ)).
Put mε=Zε/(2Eε); mε→μ with mε−μ=O(ε²). The actual cε and mismatch dε=cε−bε/(2νε) have components
    dε=(ε(−Δv−mε v), (μ−mε)θ).
Bε=4ε²ν0² ||−Δθ−μθ||²>0 (strict Vθ). Therefore
    δε= [ ε²||−Δv−mε v||² + (μ−mε)²||θ||² ] / ||−Δθ−μθ||²
         =O(ε²)→0.
The actual initial production and dissipation are
    Pε=2εν0 ||−Δθ−μθ||²=2εν0 ||θ||² Vθ,
    Dε=εν0 (||−Δθ||²+ε²||−Δv||²),
    Hε=εν0 ||θ||²(Vθ−μ²)−ε³ν0||−Δv||²>0
for all sufficiently small ε. Hence **actual exact smooth static continuum counterexamples** to every positive universal lower δ threshold (with viscosity variable initially), no grid omission, no probabilistic UNSAT. This does not require the numerical 16/32 witnesses, though their exact dominant plane/normal energy fractions are consistent with the construction.

## 3. R³ finite-energy localization and normalization to fixed E and ν

For each fixed ε (chosen so Hε>0 and δ small), denote the periodic field by u, its periodic Leray Lamb field by b and periodic Bernoulli gradient by ∇p_B, so u×ω=b+∇p_B. Both u,b smooth zero-mean divergence-free; b mean-zero because u×ω=∇(|u|²/2)−(u·∇)u has zero mean. They possess bounded smooth periodic vector potentials a_u,a_b, curl a_u=u, curl a_b=b (construct Fourierwise on nonzero frequencies). p_B can be taken smooth periodic mean-zero.

Let R→∞ along integer box periods. Choose smooth cutoff χ_R=1 on [-R,R]^3, supported on [-R−R^(1/2),R+R^(1/2)]^3, 0≤χ≤1, derivatives order j bounded by C_j R^(−j/2). Define U_R=curl(χ_R a_u), real smooth compactly supported and divergence-free. It agrees with periodic u in interior; boundary layer volume O(R^(5/2))=o(R³). Sup norms of U_R, fixed spatial derivatives and products are uniformly bounded for fixed ε. Therefore:
    ||U_R−χ_R u||_{H^k}=o(R^(3/2)) for fixed k;
    ||−ΔU_R−χ_R(−Δu)||₂=o(R^(3/2));
    ||U_R×curl U_R−χ_R(u×ω)||₂=o(R^(3/2)).
These follow from agreement inside and outside, bounded transition derivatives, and boundary volume; periodic L² means over interior converge to exact normalized means.

The true full-space Leray projection is controlled WITHOUT assuming periodic pressure locally: P_R³(χ_R∇p_B)=−P_R³(p_B∇χ_R)=o_{L²}(R^(3/2)) because P annihilates full-space gradients and is an L² contraction. For b use curl(χ_R a_b), which is divergence-free and differs from χ_R b by ∇χ_R×a_b=o_{L²}(R^(3/2)). It follows
    ||P_R³(U_R×curl U_R)−χ_R b||₂=o(R^(3/2)).
Thus E_R/(2R)^3→E_torus, Z_R/(2R)^3→Z_torus, m_R→m_torus; same normalized limits for P_R,D_R,B_R,L_R,H_R by Cauchy and the preceding norm limits. Since B_torus>0, δ_R→δ_torus and H_R>0 for all sufficiently large R. These are admissible finite-energy R³ initial velocities, not global trajectories assumed regular. All nonlinear projection and generated frequencies are included.

Now fix arbitrary viscosity ν*>0 by amplitude-time scaling ũ=s U_R, viscosity ν̃=s νε with s=ν*/νε. This preserves δ and positivity of H (b scales s²,c scales s, H scales s³). On R³ apply exact NS scaling uλ(x)=λ ũ(λx), time scaling λ², same viscosity. Eλ=λ^(−1)Ẽ, Zλ=λ Z̃, Hλ=λ³ H̃, Bλ and Lλ both scale λ³, so δ unchanged. Choose λ=Ẽ/E*. Combined with ε small and R large, produces the theorem. No fixed high Sobolev bound claimed; constants may be extremely large. The result excludes even lower bounds depending only on E*,ν*, not estimates depending on the complete fixed initial datum and its trajectory.

## 4. Dynamic physical distinction: special periodic family is regular and slow

The original 2.5D periodic family evolves exactly under full NS in the invariant z-independent class: uε(t)=(ε v(τ),θ(τ)), τ=ε t, viscosity νε=εν0. Planar v solves unforced 2D NS with ν0 (in this particular shear case v simply decays by heat); θ solves passive scalar θ_τ+v·∇θ=ν0Δθ. Hence the periodic members are smooth globally. The localized R³ three-dimensional fields do not inherit that conclusion.

Write Zε=Zθ+ε²Zv and Hε=ε Hθ+ε³ Hv, where Hθ=Zθ,τ/2 etc. For any fixed slow-time interval [0,T] on which Zθ has a positive lower bound,
    J_+(0,T/ε)=ε∫₀ᵀ (Hθ+ε² Hv)_+²/(Zθ+ε² Zv)^3 dτ = O_T(ε).
A smooth nonzero scalar with positive gradient at t=0 satisfies this on a short fixed interval by continuity; no assertion over arbitrary T or a repeated infinite cycle. This exact scaling is a concrete demonstration of why arbitrarily good instantaneous efficiency does NOT imply divergent record action, and why static lower δ cannot be the proof of global regularity. Low δ can occur in physically coherent, slowly evolving regular flows with a genuinely small action price on finite slow windows.

## 5. Relation to numerical adversarial search

The exact 16/32 positive-mode optimized witnesses have energy in plane y=z fraction 1−~1.63e−14, dominant normal polarization energy fractions ~.9999999006 and .9999999061 respectively. This is nearly 2.5D; the exact construction above does not rely on their phases or numerical optimum. It uses a different explicit shear/high-frequency scalar eigenfunction. SAT and exact rational replay of the finite panels remain independently useful, and cannot certify continuum UNSAT. The present theorem is an independent continuum counterexample to such a universal bound, not an NS singularity.

The ongoing actual full 3D numerical evolutions and N192/N256 are distinct: ID14 loses positive H after initial improved efficiency; strongly near-planar 16-mode witness can maintain near-perfect alignment longer. Neither observation nor this theorem proves or refutes cumulative damping for arbitrary initial data.
