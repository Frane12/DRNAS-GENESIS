# CORE: actual same-fluid decline and recharge of ξF with positive matched pressure

**DOKAZANO, existential finite genuine smooth unforced 3D NS history on ℝ³:** the shifted augmented pressure/normalization storage S^+=ξF (GENESIS 0f620eda49673c3d624e0578d93563c9b72cdbf7, κ=1/5 fixed) can strictly decrease and then strictly increase at three successive actual times on a single fixed smooth compact initial field and fixed positive viscosity, while χ>1 throughout and actual matched pressure z>0 throughout. The recharge is of the full augmented storage, not a claim that the pressure-only P=ξ z_+ has separately declined/recharged. It arises here mainly through real centered covariance storage crossing zero, with activation staying on. No proof of infinite repeated regeneration, divergent cumulative total net, or global regularity; no new J_E/A, ¾D3.

Definitions as prior: U=||u||²,Z=||ω||²,A=||∇ω||²,c=Z/U,P=∫ω·q,Y=P−νA,k=Y/Z, χ=UY/(νZ²), threshold 1, ξ=(1−1/χ)_+ on χ>0. ρ=|ω|²/Z,b=log(1+ρ/ε), B=∫ρb,W=b−B. Set C_p=∫b(j−(P/Z)ρ), j=ω·q/Z, D_b=∫b|∇ω|²/Z, I=∫|∇ρ|²/(ρ+ε), m=A/Z. Then exact K=C_p+ν(mB+D_b+I/2), X=K/(νcB). Actual Π_b=−∫b ω·Hess p ω/Z and z=Π_b/(2ν²c²B). Shifted storage
```
F=κ/2 (X+1/κ)^2+κ z_+,
Splus=ξF.
```

## 1. Independent control of P and actual C_p at a shear snapshot

Use normalized periodic (2π)^3 first, ε=1/16. Base u=(sin y,0,sin x) has exact Euler shear evolution and P=C_p=0 at t=0. As proved by strict size-biased covariance in 145e6932874fe0de3303758279b6377d44f8d1e5, actual Euler P'_E=1/4>0 and C'_{p,E}>0 at this base, including all density normalization. These strict instantaneous signs persist for small smooth velocity perturbation since Euler derivative is continuous in high Sobolev/smooth topology (actual pressure multiplier on torus bounded in H^m).

Vary only vertical component w=sin x+γ w1(x,y) at base. Let f=−cos x sin y, X0=cos²x, Y0=cos²y, ρ0=X0+Y0, r=ρ0+ε, b0=log(1+ρ0/ε), W0=b0−∫ρ0 b0. Exact first variations at γ=0:
```
P_1=∫ f w1,
(C_p)_1=∫ f H0 w1,  H0=W0+2Y0/r.
```
Indeed P=−∫cos y w_x w_y, hence P_1=−∫cos y cos x ∂y w1=∫f w1. At P=0 base j=0 identically, C_p first variation is ∫W0 j_1 (derivatives of b,ρ and denominators multiplying zero or subtracting mean), j_1=−cos y cos x ∂y w1 as Z=1 there. Integrating by parts gives ∂y(W0 cos y cos x)=f(W0+2Y0/r). H0 nonconstant on {f≠0}, e.g. near y=π/2, varying x changes log density; therefore variance in f²-weight is strictly positive. Let Hbar=∫f²H0/∫f² and choose fixed e>0 small. Set
```
w1=f(Hbar−H0+e).
```
This is smooth even in x, odd in y, x mean zero (cos sign changes and H0 depends only squares). P_1=e∫f²>0 and (C_p)_1=−∫f²(H0−Hbar)²+e∫f²H0<0 for small enough e. Thus positive P can coexist with negative actual centered covariance, not inferred from arbitrary scalar variables.

## 2. Positive true pressure and actual finite Euler preparation

Use previous pressure-positive even-y perturbation w_p from cfaf4c57e4ab4e7628ebece4dfe7ebbe32e46f39 (direct variational proof there, not a fictitious stress). Choose fixed sufficiently small η>0 and put w_even=sin x+η w_p, odd in x/even in y, zero x mean. Then for u=(sin y,δ sin x,w_even), actual p=δ cos x cos y, and the δ first coefficients of Π_0,Π_b,Π_W are strictly positive at δ=0. At δ=0 P=C_p=0 exactly for even-y w_even; first variations in the fixed w1 above remain positive and negative respectively by continuity in η. Actual Euler derivatives P'_E,C'_{p,E} remain strictly positive in a small smooth-data/time neighborhood of original base.

Now set w=w_even+γ w1 with one fixed small γ>0. At δ=0, initial P≥cγ>0 and C_p≤−cγ, with upper magnitudes O(γ) (Taylor and strict derivatives). On the actual Euler solution, P'_E,C'_{p,E} stay bounded above and separated positively below on a common sufficiently short interval by smoothness and local Euler evolution. Thus for δ=0, P>cγ throughout a time interval [0,t3] of length O(γ), C_p increases through zero at a time t2 and reaches C_p≥cγ at t3 (take t3 large enough multiple of γ within small interval). Endpoint C_p(0)≤−cγ, C_p(t2)=0, C_p(t3)≥cγ.

We must retain actual positive pressure during this evolution, not merely initial field. In 2D3C, horizontal flow evolves by full 2D Euler or NS independently of vertical w, which evolves by the actual linear advection-diffusion equation. At δ=0 horizontal u=(sin y,0) is exact steady Euler; pressure is zero for all time, independently of w. For Euler with small δ>0, smooth local dependence on δ (differentiability obtained by linearized Euler energy estimates in sufficiently high norms at smooth data) implies horizontal velocity differs by O(δ) and pressure Hess by O(δ) uniformly on short interval, and Π_b/δ extends continuously to δ=0. This quotient at t=0 is strictly positive from pressure seed proof for γ sufficiently small. Hence by choosing γ small enough beforehand, on [0,t3]=O(γ) the δ-scaled pressure remains strictly positive and bounded above (positive initial margin at γ=0, continuity in γ,t,δ). Choose one fixed δ>0 sufficiently small, in particular δ≪γ². Continuous actual Euler dependence preserves P≥cγ and the strict endpoint C_p signs, and positive actual derivative C_p′, so an actual zero t2 in (0,t3) still occurs; shrink constants and adjust t2 within same interval if needed. On this actual finite Euler preparatory path,
```
P≥cγ>0, Π_b∈[cδ,Cδ]>0,
C_p(0)≤−cγ, C_p(t2)=0, C_p(t3)≥cγ,
U,Z,c,B bounded above and bounded away 0.
```
The fixed pressure coefficients depend on selected η,γ,δ, not arbitrary assumed independence.

## 3. Fixed positive-viscosity actual periodic trajectory has strict recharge

Fix the selected smooth periodic initial field, including η,γ,δ. Now choose sufficiently small positive ν. Standard finite-time local smooth inviscid convergence for periodic smooth data on the short preparatory interval follows directly from uniform high Sobolev Euler/NS local estimates (viscosity nonnegative) and difference energy estimate with forcing νΔu_E; higher norms by interpolation. Thus all scalar functionals U,Z,A,P,C_p,B,D_b,I,Π_b converge uniformly to Euler values; pressure Hess follows actual Poisson multiplier. For fixed γ,δ, P stays strictly positive and Π_b strictly positive when ν sufficiently small. Since χ=(U/Z²)(P/ν−A), χ>1 on whole interval and ξ→1 uniformly as ν→0. All normalization exact. On this genuine actual NS history the scaled storage satisfies uniform convergence
```
ν² Splus(t) →
 κ/2 (C_{p,E}(t)/(c_E(t) B_E(t)))²
 +κ Π_{b,E}(t)/(2 c_E(t)² B_E(t)).
```
This is a limit of actual positive-viscosity solutions, not treating Euler path as NS. At t2 first term zero, remaining pressure term O(δ). At t=0,t3 first term ≥cγ² while pressure nonnegative. Choosing δ small enough relative to γ² gives strict endpoint gap in limiting storage; one sufficiently small **fixed positive ν** therefore yields
```
Splus(0)>Splus(t2)<Splus(t3), χ>1, z>0 on [0,t3].
```
Because all denominators and z positive, storage is smooth there. It has genuine decreasing and increasing subintervals (mean value theorem and continuity). No deactivation/reset: ξ stays active throughout, Z′=2Y>0 globally from original initial state. This is a true storage recharge, primarily via reversal of centered covariance, not a statement on pressure-only storage sign. All terms including pressure and viscosity are actual, positive parameter choices remain fixed during solution.

## 4. Rigorous simultaneous finite-time localization to R³

Do not replace periodic trajectory by a prescribed cutoff path. Let selected actual smooth periodic NS solution on [0,t3] be u_per(t), p_per(t). It has smooth periodic mean-zero vector potential a_per(t). Choose cutoff c_L equal 1 on cube Q_L side L, transition width sqrt(L), with O(L^{-j/2}) derivatives. Use approximate divergence-free localized trajectory ū_L(t)=curl(c_L a_per(t)), comparison pressure p̃_L=c_L p_per(t). Define actual compact solenoidal data u_L(0)=ū_L(0) and let u_L(t) be the genuine whole-space unforced NS solution with the **same fixed ν**. V_L=L³. Choose ε_L=(1/16)/V_L fixed on each selected trajectory so V_Lρ_L→ρ_per; not normalize with periodic Z in actual differential equation.

### Uniform local time and derivatives, no hidden large-support lifespan

We need a lifespan lower bound independent of L on this sufficiently short fixed interval. Here is a standard direct a priori argument. Take integer m large, α∈(0,1). Initial C^{m,α} norms of ū_L(0) uniformly bounded independent of L (all periodic derivatives bounded, cutoff derivatives controlled). For smooth finite-energy whole-space u, pressure gradient estimates
```
||∇p||C^{m,α}≤C_{m,α} ||u||C^{m,α}²
```
have constants independent of support: low Fourier blocks of ∇p=∇(-Δ)^-1∂i∂j(u_i u_j) have order-one symbol and L¹ dyadic kernel bounds C2^j (sum j≤0 finite, including derivative/Hölder weights); high blocks of ∇(-Δ)^-1 tr((∇u)²) gain one derivative from C^{m−1,α}. This gives inhomogeneous Hölder bound via noninteger Hölder/Besov equivalence, or directly local singular-integral Hölder estimate and integrable |x|^-4 tail. Differentiated velocity transport-diffusion equations to order m have source bounded in C^α by C||u||C^{m,α}² (all transport commutator derivatives at most m). Scalar/vector component transport-diffusion C^α estimate follows using Lipschitz flow (for ν>0 same Brownian translations in two stochastic characteristics; their separation growth bounded by exp ∫||∇u||∞, Duhamel for source). It is uniform in ν≥0. Bootstrap then yields common bound M(t)=||u||C^{m,α}≤2M0 on a time depending only on uniform M0,m,α, independent of L. Smooth H^m energy estimate with bounded ∇u gives global H^m(t)≤C H^m(0) (O(V_L^1/2)); local smooth existence plus continuation using this finite H^m bound ensures actual whole-space solution through that common time for each finite L. Choose γ sufficiently small in prior parameter construction that t3 lies in this uniform interval (initial C^{m,α} norms across small η,γ,δ uniformly bounded). No uniform global future regularity claim. This also supplies uniform pointwise derivative bounds needed below.

### Approximate residual and actual stability

Inside Q_L, ū_L=u_per exactly and p̃_L=p_per; outside its expanded support all zero. Hence physical residual R_L=∂tū_L+(ū_L·∇)ū_L+∇p̃_L−νΔū_L is supported in transition, with uniform bounded coefficients and volume O(L^{5/2}), so ||R_L||₂=O(L^{5/4}) uniformly in time. Compare actual e=u_L−ū_L, divergence-free. Actual difference energy and incompressibility give
```
(1/2)d||e||₂²/dt+ν||∇e||₂²
 ≤||∇ū_L||∞||e||₂²+||R_L||₂||e||₂.
```
Pressure cancels, self-transport cancels, e(0)=0. Thus sup_t||e||₂=O(L^{5/4})=o(V_L^1/2). Uniform H^m norm O(V_L^1/2) for actual and approximate fields and interpolation yield ||e||H^k=o(V_L^1/2) uniformly for any fixed k<m. Pick m large enough for all requested moments/derivatives.

Actual pressure difference with p̃_L has Poisson source equal tr((∇u_L)^2)−tr((∇ū_L)^2) plus transition error. L² norm of first O(||∇e||₂)=o(V_L^1/2) by uniform derivative bounds, second O(L^{5/4}); Fourier Hessian inverse-Laplacian tensor contraction gives ||Hess(p_L−p̃_L)||₂=o(V_L^1/2). Thus actual pressure retained, no spurious cutoff pressure assumption.

### Transfer of true normalized functionals throughout interval

Cube averaging for approximate trajectory gives U_L/V_L→U_per,Z_L/V_L→Z_per,A_L/V_L→A_per,P_L/V_L→P_per uniformly in time; actual e convergence and bounded derivatives imply same. With fixed ε_L, scalar local log density is b_L=log(1+|ω_L|²/(Z_L ε_L)), denominator Z_L ε_L→Z_per/16>0. Uniform smooth bounded coefficients and normalized L²/H^k difference imply B_L,C_p,L,D_b,L,I_L converge to periodic values with correct scalings (all integrands divided by Z_L or V_L, at least quadratic amplitude/gradient weight; products differences bounded by o(V_L) via Cauchy and uniform pointwise derivatives). For example I_L=∫4|ω_L·∇ω_L|²/[Z_L(|ω_L|²+Z_L ε_L)], uniformly nonsingular in these scaled variables. This controls actual tails outside approximate support as well, not merely plateau. Π_b,L likewise converges from actual pressure Hess L² difference times bounded b|ω|² L²=O(V_L^1/2), division by Z_L~V_L, and actual vorticity coefficient convergence. Thus c,χ,ξ,K,X,z,F,Splus converge uniformly over this same fixed physical interval at same fixed positive ν, including true mean subtraction. All positive denominators and sign gaps hold on verified compact interval only.

Choose one finite sufficiently large L. Its genuine actual whole-space solution satisfies strict inequalities Splus_L(0)>Splus_L(t2)<Splus_L(t3) with χ_L>1 and z_L>0 throughout. It has true increasing enstrophy from t=0 (active Y>0), actual positive viscosity and pressure, finite energy, and no restart. This is a single fixed initial datum and physical history, not concatenating independent trajectories or prescribing periodic path.

## 5. Scope and first cumulative gap

Proof establishes one actual active decline/recharge of the FULL shifted augmented Splus, with actual positive matched pressure and complete normalization, through crossing of centered covariance. It does not show pressure-only positive part ξz_+ itself has a strict minimum, nor distinguish separately the internal P↔Q exchange sign over whole interval; both remain in original signed law bd608540... No infinite or arbitrarily repeated fixed-data regeneration is proven. Data-dependent constants can absorb a finite recharge, and later compensation is not excluded. The earlier finite-family lag and this actual finite same-history recharge jointly refute imposing monotonicity, immediate dominance, or a required single direction of augmented pressure/storage evolution. They do not prove the uniform cumulative estimate impossible. All previously protected budgets untouched. GLOBAL REGULARITY — OPEN.
