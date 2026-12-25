# Minimal movement price does not bound instantaneous critical production

**Scope:** actual unforced NS, fully signed; exact local obstruction, not a cumulative R_rem counterexample. No use of ¾D₃.

## 1. Periodic exact witness, one fluid and one pair

Take the actual reflection-equivariant Fourier family of axial_reflection_recharge_core.py with abc=(2,−2,2,2), h=4, ν=1/1000 on the 2π-periodic cube (mean-normalized energy and enstrophy). At the axial points x_U=(π/2,0,0), x_V=0 the endpoint velocities coincide, U=V=8e₁. Thus q=0, d=0, d⊥=0, n′=0 by the exact material kinematics. Both coordinate reflection symmetries remain along the unique smooth NS trajectory. In particular no angular brake is available anywhere along this pair's smooth history.

Independent exact Fourier convolution with every quadratic output retained gives:
- P=4, A₂=63, H=P−νA₂=3937/1000>0.
- ∂₁p(U)=16, ∂₁p(V)=−184/15.
- Δu₁(U)=−16, Δu₁(V)=−12.
- q′=−424/15−1/250=−21203/750<0 (actual acceleration difference, pressure and viscosity both included).

For the soft critical axial stock S=κρ⁻³(h(U)−h(V))q, κ=13/4, h(v)=v³/(v+1), the stock and its first derivative at q=0 are exactly zero, but
S″(0)=2κρ⁻³ h′(8)(21203/750)²>0,
h′(8)=1216/81, ρ=π/2. Derivatives of ρ⁻³ do not contribute at t=0 because the stock numerator and its first derivative vanish. The physical movement stock J=(U+V)q² at positive collinear speeds; here w=(U+V)/2, J=w(|d|²+σ²). Therefore on THE SAME pair approaching t=0 from the right, with q′(0)=−c<0,
q=−ct+O(t²), S′=2κρ₀⁻³h′(8)c²t+O(t²)>0,
ρ⁻³J=16ρ₀⁻³c²t²+O(t³).
Hence S′/(ρ⁻³J)→∞, and the ratio of the respective time integrals from 0 to t also diverges like 1/t. Both integrals themselves tend to zero. H remains positive for a nonzero local interval by continuity. There is no contradiction to a finite total movement budget, a Cauchy–Schwarz bound involving actual acceleration, or an estimate with an additional legitimate stock term. This rejects only a standalone linear instantaneous absorption or standalone integral domination by the movement action on every short interval. The paired first derivative at exact d=0 is not falsely assigned a positive sign.

## 2. Arbitrarily large actual pointwise gross production, arbitrarily small actual movement price, fixed E₀ and ν on ℝ³

The periodic witness above has zero mean: every input Fourier mode has k₂ or k₃ equal to ±1, hence there is no k=0 mode. The periodic vector potential may be chosen Ahat_per(k)=i k×uhat_per(k)/|k|² on these finitely many nonzero modes, with zero mean; curl A_per=u_per, so it is smooth and bounded. Let χ smooth compact radial, 0≤χ≤1, equal 1 on a unit ball. Define v_L=curl(χ(x/L) A_per(x)), and if necessary average over the two coordinate reflections in transverse planes, with the corresponding vector transformation. The result remains solenoidal and C_c∞, agrees with u_per on the ball |x|≤L, and has uniformly bounded velocity and derivatives as L→∞. The reflection averaging changes only the O(L⁻¹) cutoff-gradient correction because u_per and χ are already equivariant. On the fixed axial pair U,V its velocities and velocity Laplacians agree exactly with the periodic values.

Full ℝ³ Poisson pressure is p_L=∂ᵢ∂ⱼG*(v_{L,i}v_{L,j}), G=(4π|x|)⁻¹. Its gradient differs from the periodic pressure gradient on the pair by O(L⁻¹): near the pair the products coincide identically, and the far derivative kernel ∂ₖ∂ᵢ∂ⱼG=O(|x|⁻⁴) is absolutely integrable outside the ball. For the smooth periodic field this distributional convolution gives its Fourier pressure gradient, with its zero pressure mode irrelevant (the derivative kernel kills the constant). Thus for L large enough the actual pressure relative acceleration q′_p remains strictly negative; pressure was not assigned independently of the velocity. Also the inviscid enstrophy production P_L is positive for large L. Indeed the exact cubic expression
P_L=−∫ ∂ⱼv_{L,i}∂ⱼv_{L,k}∂ₖv_{L,i}
equals the χ³-weighted periodic cubic integral plus O(L²), using the uniformly bounded derivatives and O(L⁻¹) error. Periodic averaging gives leading L³(∫χ³)P_per where P_per=4>0. Fix one such finite L and call this actual compact datum u_*; its two axial initial endpoints have equal velocities 8, separation ρ_*=π/2, pressure relative acceleration c_*<0 and positive nonlinear P_*.

For any E₀>0,ν>0, rescale initial datum by u_R(x,0)=A_R u_*(x/R), A_R=(E₀/E[u_*])^{1/2}R⁻³/². Total energy is exactly E₀ for every R. In the convective variables ξ=x/R, θ=A_R t/R, u_R=A_R w_R, the effective viscosity ε_R=ν/(A_R R)=O(R^{1/2})→0. Uniform short-time smooth estimates in high H^m for Euler and NS with fixed smooth data and 0≤ε_R≤1 follow from usual Sobolev energy estimates: the viscous term is nonpositive, and the lifespan lower bound depends on the fixed H^m norm. Choose m sufficiently high to control C³ and all pressure derivatives used here. Particle trajectories in these variables solve ξ′=w_R. Continuity and Taylor estimates uniform in ε_R (using bounded higher derivatives and Poisson Riesz transforms) imply
qhat(θ)=(c_*+O(ε_R))θ+O(θ²),
dqhat/dθ=c_*+O(ε_R)+O(θ),
with normalized endpoint speeds approaching 8 and separation approaching ρ_*>0. The normalized nonlinear enstrophy production also stays positive on a common small interval, while the normalized dissipation ε_R A₂ stays small. Thus H_R>0 near the selected physical time for all sufficiently small R. Both axial symmetries persist exactly.

Choose θ_R=R⁵ (dimensionless lengths in fixed reference units). At the selected physical time t_R=R θ_R/A_R=Θ(R^{15/2}),
q_R=Θ(A_R θ_R) with negative sign, ρ_R=Θ(R), U_R,V_R=Θ(A_R)>0, dq_R/dt=Θ(A_R²/R)<0.
Use h(A_R v)/A_R²→v² and h′(A_R v)/A_R→2v uniformly for v near 8. Then
- raw physical critical stock S_R=Θ(R⁻³ A_R³ θ_R²);
- positive S′_R=Θ(R⁻⁴ A_R⁴ θ_R)=Θ(R⁻⁵), since actual force derivative dominates geometry by one power of θ_R (the radial kernel drift is also nonnegative here);
- actual movement integrand ρ_R⁻³J_R=Θ(R⁻³ A_R³ θ_R²)=Θ(R^{5/2})→0.
The asymptotic constants are strictly positive. To see the leading force sign, write Δh=h(U)−h(V)=q C_e, with C_e∼16A_R>0; B=κ C_e q². Then B′=2κ C_e q q′+κ C_e′q²: the first is positive of order A_R⁴ θ_R/R, the second is O(A_R⁴ θ_R²/R) by smooth h′,h″ and uniform endpoint acceleration. Thus the leading asymptotic cannot be an artefact of a normalization sign. The full radius term is kept and is smaller.

This rules out a universal *pointwise* bound of gross S′ by the instantaneous small movement cost, even at fixed finite E₀ and fixed ν, with H>0 and actual full pressure. These are different initial data R; the selected interval shrinks, and its cumulative pointwise production over [0,t_R] is O(R^{5/2})→0. No claim is made about divergent cumulative or spatially integrated R_rem, and this sequence may fall inside previously controlled fine regimes. The exact zero-movement witness and this family are regression tests against an incorrect local domination claim, not against cumulative regularity.

## 3. Native CORE finite panel

The companion program uses 7 exact Fourier geometries with coincident longitudinal endpoint speeds, and 4 rational perturbations each, 35 rows total. It checks full pressure in two independent exact convolution forms, every mode's reflection and solenoidality, initial signed production, and true derivative at zero movement. It builds finite selector CNFs and runs native CORE on the actual rows, independently checking selection certificates. SAT means existence among actual finite Fourier data; the no-first-derivative-at-zero result has the direct mathematical proof above, independent of finite UNSAT. No CDCL fallback.

## 4. Strengthening: two separate high-speed blobs, fixed physical pair radius

The preceding family has shrinking pair radius, so we also give a fixed-distance version. Use the same fixed compact solenoidal reflection-equivariant u_* from §2. Let ξ_U=(π/2,0,0), ξ_V=0. For R>0 small, let w_{R,0}(ξ)=u_*(ξ)+u_*(ξ-D_R e₁) with D_R=1/R+π/2. Their supports are disjoint for small R; the two chosen endpoints are ξ_U in the first copy and ξ_V+D_R e₁ in the second. The physical radius after multiplying ξ by R is exactly 1. Endpoint velocities are both 8e₁ and axial symmetries remain exact. Initial P of the sum is exactly 2P_*>0 by locality and disjoint supports. Initial energy is exactly 2E[u_*]. For any fixed E₀,ν>0, let
A_R=(E₀/(2E[u_*]))^{1/2}R⁻³/²,quad u_R(x,0)=A_R w_{R,0}(x/R).
Then E[u_R]=E₀, ε_R=ν/(A_R R)→0. The normalized H^m norms of w_{R,0} are uniformly bounded in R by twice those of the fixed u_* (exact square sum for integer m by disjoint supports). Uniform short-time bounds in sufficiently high H^m for Euler/NS, including all derivatives needed for Taylor of the actual pair velocities, follow with a lifespan independent of separation. Pressure of the sum initially is sum of the two pressures because the tensor products have disjoint supports. The pressure-gradient contribution of the other copy at either endpoint is O(D_R⁻⁴), by ∂∂∂G=O(r⁻⁴) and fixed compact kinetic mass. Therefore the actual normalized relative acceleration still tends to c_*<0 as R→0, viscosity included (O(ε_R)). The normalized H stays positive for a short uniform interval by smooth estimates and initial P=2P_*>0.

In normalized convective time θ, the axial relative velocity is qhat(θ)=(c_*+O(ε_R+D_R⁻⁴)) θ+O(θ²) with uniform remainder. The normalized endpoints move by O(θ), so the physical distance is ρ=1+O(R θ), n fixed. Both speeds are Θ(A_R)>0, and the actual q′=Θ(A_R²/R)<0. Choose θ_R=R³. Then
q=Θ(A_R θ_R)<0,quad 
ρ⁻³J=Θ(A_R³ θ_R²)=Θ(R^{3/2})→0,quad
S′=Θ(A_R⁴ θ_R/R)=Θ(R⁻⁴)→∞.
Here the same exact B=κ C_e q² derivative argument from §2 applies, since C_e∼16A_R and C_e′ contributes one extra factor θ_R. The radial term is smaller and nonnegative. This fixed-radius obstruction has the same physical E₀ and ν, positive global H, and no angular motion, without relying on a shrinking pair separation. The physical time t_R=R θ_R/A_R=Θ(R^{11/2}); the integrated pointwise production through that time is O(R^{3/2})→0. There is still no assertion that these pairs constitute the unmatched outer sector under its *actual* adaptive masks, or that their spatially integrated critical production diverges. The proof rules out an unrestricted pointwise domination by the movement action, including at a fixed physical radius. It does not rule out a genuinely coupled cumulative inequality or appropriate acceleration accounting.
