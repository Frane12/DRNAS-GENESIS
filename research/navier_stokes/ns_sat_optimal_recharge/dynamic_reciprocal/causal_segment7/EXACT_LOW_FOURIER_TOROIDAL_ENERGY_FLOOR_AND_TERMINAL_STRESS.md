# Exact low-frequency toroidal energy floor and terminal stress compatibility

27 Dec 2026. **DOKAZANO** for the stated data and smooth pre-terminal R³ dynamics; **OTVORENO** arbitrary-data global regularity. This is a genuine exclusion of one energy-degeneration branch of the product-record/Osgood analysis, not a proof of bounded UZ. No fresh J_E/A debit, no change to ¾D3.

## 1. Hypotheses, normalization, and first Fourier jet

Let u be a real unforced incompressible smooth finite-energy NS solution on R³ over [0,T*) with viscosity ν>0. Fix a finite upper horizon T>0, and restrict to 0≤t<min(T*,T) (the same estimates hold at any included smooth endpoint). Assume u0 is Schwartz and divergence-free, or more generally smooth admissible data with ∫(1+|x|²)|u0| dx<∞. Set U=||u||₂²=2E, Z=||∇u||₂², U0=U(0)>0. Smooth energy identity gives U(t)+2ν∫₀ᵗZ=U0. No bound on Z or U from below is presupposed.

Unitary Fourier convention c0=(2π)^(-3/2), û(k)=c0∫e^(-ik·x)u(x) dx. Define the real matrix A_ij=∫x_j (u0)_i dx in this note ONLY (not the palinstrophy A elsewhere); below write A_imp for this matrix, and M2=∫|x|²|u0| dx. Solenoidality gives n·û0(ρn)=0, every unit n and ρ>0. Continuity at zero gives û0(0)=0. Taking the first derivative at zero gives nᵀA_imp n=0 for every n, hence A_impᵀ=−A_imp. Taylor with |e^(−ia)−1+ia|≤a²/2 gives

    û0(ρn)=−i c0 ρ A_imp n + R0(ρ,n),
    |R0|≤ c0 ρ² M2/2.

This is the angular-impulse jet (equivalent to nonzero ∫x×u0). The claim below does not assume the spatial first moment of u(t) continues to exist absolutely.

## 2. Uniform quantitative exterior energy control, from already finite budgets

Choose a fixed radial C∞ cutoff χ on R³, zero for |x|≤1, one for |x|≥2, 0≤χ≤1; fix constants C∇=||∇χ||∞ and CΔ=||Δχ||∞. For χ_R(x)=χ(x/R), multiply the local kinetic-energy identity by χ_R and integrate:
    
    d/dt ∫χ_R |u|² + 2ν∫χ_R |∇u|²
     = ν∫(Δχ_R)|u|² + ∫∇χ_R·((|u|²+2p)u).

Pressure is the actual full NS pressure p=Σ R_iR_j(u_i u_j) up to a time constant, fixed by this L^(3/2) representative. The classical Riesz-transform L^p bounds with p=3/2 give ||p||_(3/2)≤C_P||u||₃², for instance C_P=Σ_ij ||R_iR_j||_(L^(3/2)→L^(3/2)); no L∞ Leray bound. Let C_S be any valid universal homogeneous Sobolev constant for ||u||₆≤C_S||∇u||₂ (componentwise or via |u|). Interpolation and the energy account give

    ∫₀ᵗ ||u||₃³ ds ≤ C_S^(3/2) U0^(3/4) T^(1/4) (U0/(2ν))^(3/4).

All flux terms therefore belong to L¹(dt dx); bounded exterior cutoff can be justified by first inserting compact outer cutoffs and passing to infinity using these integrable densities. Discarding the nonnegative localized dissipation merely uses the original energy bound, not a new dissipation budget. For every smooth time in the horizon,

    ∫_|x|≥2R |u(t,x)|² dx ≤ a_R,
    a_R=∫_|x|>R |u0|² dx + CΔ ν U0 T/R²
        + C∇(1+2C_P) C_S^(3/2) U0^(3/4) T^(1/4) (U0/(2ν))^(3/4)/R.

In particular a_R→0 as R→∞ with all input bounds depending only on u0,ν,T and fixed universal constants. This is explicit uniform tightness, independent of maximal future enstrophy, higher norms or the number of records.

## 3. Full Duhamel law, pressure projection and exact toroidal cancellation

Let T_ij(s)=∫u_i(s,x)u_j(s,x)dx, a real symmetric positive-semidefinite matrix, tr T(s)=U(s). Let Π_n=I−nnᵀ. Frobenius norm is denoted ||·||_F. Splitting at |x|=2R and using |e^(-ik·x)−1|≤min(|k||x|,2), ||u⊗u||_F=|u|², gives

    ||widehat(u⊗u)(ρn,s)−c0 T(s)||_F ≤ c0 (2ρ R U0 +2a_R).

On every smooth prefix the exact projected NS Duhamel formula is

    û(ρn,t)=e^(−νρ²t) û0(ρn)
      −iρ ∫₀ᵗ e^(−νρ²(t−s)) Π_n widehat(u⊗u)(ρn,s)n ds.

It follows from ∂_t u=−P div(u⊗u)+νΔu; all generated modes remain. Formula holds as an L² Fourier identity, and a continuous representative away from k=0 is supplied by its RHS. Indeed u⊗u∈L¹_x with norm ≤U0, and finite time gives dominated convergence for the Fourier integrals.

Set g(n)=−i A_imp n and G²=∫_S²|g|²dΩ=4π||A_imp||_F²/3. The toroidal angular projection kills the leading nonlinear pressure-projected stress **exactly at each s**:

    ∫_S² overline(g(n))·(−iΠ_n T(s)n) dΩ
      = ∫_S² (A_imp n)·T(s)n dΩ
      = (4π/3) tr(A_impᵀ T(s)) =0.

The first equality uses n·A_imp n=0, not isotropy of T. Thus for A_imp≠0 and d=G/√(4π)=||A_imp||_F/√3,

    Re∫_S² overline(g)·û(ρn,t) dΩ
    ≥ c0 ρ G² e^(−νρ²t)
       −c0 ρ √(4π)G [ρ M2/2 + T(2ρ R U0+2a_R)].

By a_R→0 choose a finite deterministic R from the above data with 2T a_R≤d/8; then choose ρ0>0 satisfying νρ0²T≤1/4 and ρ0(M2/2+2TRU0)≤d/8. No transcendental bounds needed: e^(−νρ²t)≥1−νρ²t≥3/4. The bracket is ≤d/4 for every 0<ρ≤ρ0. Hence Re∫overline(g)·û≥c0ρ G²/2. Cauchy–Schwarz in n and Plancherel, with measure d³k=ρ²dρ dΩ, imply the explicit positive floor

    ||û(ρ·,t)||_(L²(S²))² ≥ c0² ρ² G²/4,
    U(t) ≥ ∫₀^ρ0 ρ² ||û(ρ·,t)||² dρ
         ≥ c0² G² ρ0^5/20 = ||A_imp||_F² ρ0^5/(120π²)>0.

The constants above depend only on allowed initial data, viscosity, and the specified finite upper horizon. Thus the possible U→0 degeneration cannot occur in finite time for this nonzero-impulse sector, independently of any possible enstrophy growth. In particular log(U0/U) and ∫c dt=log(U0/U)/(2ν), c=Z/U, are uniformly bounded there. No new treatment of the nonlinear Osgood complement with U bounded below is supplied; this floor alone does not bound UZ.

## 4. Broader terminal compatibility, including zero impulse

Define S(t)=∫₀ᵗ T(s) ds (matrix, distinct from strain). The same Duhamel formula uniformly in the finite horizon gives

    û(ρn,t)/(−i c0 ρ)= A_imp n + Π_n S(t)n + e(ρ,n,t),

where a quantitative pointwise error bound in Euclidean norm is

    |e| ≤ ρM2/2 + νρ² T ||A_imp||_F
          + T(2ρ R U0+2a_R) + νρ² T² U0.

Here |1−exp(−x)|≤x and ||T(s)||_F≤U0; the first and fourth terms replacing heat factors use these inequalities. In particular sup_(n,t)|e|→0 as ρ→0, taking R large first. This gives a uniform first angular Fourier jet even if ordinary spatial moments of u(t) become ill-defined.

For real symmetric S, Π_n S n is poloidal, angular L²-orthogonal to A_imp n by Section 3. The usual spherical second/fourth moments ∫n_i n_j=(4π/3)δ_ij and ∫n_i n_j n_k n_l=(4π/15)(δ_ijδ_kl+δ_ikδ_jl+δ_ilδ_jk) give

    ∫_S² |A_imp n+Π_n S n|² dΩ
       = (4π/3)||A_imp||_F² + (4π/5)||dev S||_F²,
    dev S=S−(tr S/3)I.

Now suppose T*<∞ and U(t)→0 as t↑T*. Set T=T* in these estimates. Matrix S(t) has a finite limit S*=∫₀^T* T(s) ds since ||T(s)||_F≤U0. If the preceding squared norm at S* were positive, continuity in t and the uniform angular error bound would give a strictly positive Fourier-ball energy floor near T*, contradiction. Necessarily

    A_imp=0 and S*=(tr S*/3) I.

In particular for **every** τ<T*, let v,w be orthogonal unit eigenvectors of S(τ) for maximal and minimal eigenvalue. Since vᵀ S* v−wᵀ S*w=0, PSD T(s) gives a strictly testable terminal necessary inequality

    λ_max(S(τ))−λ_min(S(τ))
      = ∫_τ^T* [wᵀT(s)w−vᵀT(s)v] ds
      ≤ ∫_τ^T* U(s) ds ≤ (T*−τ) U(τ).

Thus even with zero initial impulse a fixed actual history with accumulated Reynolds-stress spread greater than (T−τ)U(τ) rules out extinction before the specified finite upper horizon T. More quantitatively this strict positive margin persists for all t∈[τ,min(T,T*)); the spread of S(t) is bounded below by the margin by the Rayleigh characterization and the same PSD estimate; ||dev S(t)||_F≥spread/√2. The uniform Fourier remainder above then yields a positive energy floor on that later range by choosing R,ρ0 small/large in the specified order. Earlier smooth times have U(t)≥U(τ)>0. No assumption of instantaneous isotropy or monotone anisotropy has been used. Isotropy of S* is a **necessary** condition of extinction, not a sufficient one.

## 5. Scope, adversarial checks, and relation to actual product records

- The impulse sector is proper. For example take a nonzero compactly supported smooth scalar φ with u0=curl curl(φ e3) nonzero. This is real solenoidal C_c∞, and all its zeroth and first moments vanish by integration by parts twice. The quantitative toroidal proof yields no floor for this field; do not conclude its energy vanishes.
- The terminal integrated-stress criterion is conditional on the actual historical tensor or its strict lower bound. Symmetry of an entire actual history may make S isotropic, and there is no proved universal violation of the necessary terminal inequalities.
- Under fixed-ν NS scaling u_λ(x,t)=λu(λx,λ²t), U_λ=λ^(−1)U, Z_λ=λ Z, A_imp,λ=λ^(−3)A_imp, S_λ=λ^(−3)S, ρ0,λ=λρ0, T_λ=λ^(−2)T. The floor scales as λ^(−1)U; spread and (T−τ)U(τ) both scale as λ^(−3). No contradiction by contrasting different scaled data.
- The explicit a_R estimate uses only the original energy account; all pressure transport is retained, no fresh J_E/A or ¾D3. The first-jet tensor argument is fully nonlinear and pressure projected. It does not impose low-frequency locality or sign of individual trilinear transfers.
- On actual product-growing records B_c=UZ, prior exact Osgood gate g_B=(p−ν(m+c))/Z≤Cψ(L_B) still must be proved on the uncovered complement. The floor removes the U→0 alternative only for the proved subclasses and makes ∫c finite there, but says nothing universal about K_rec, g_B, or the quartic renewal lower/upper gap. The solution may still have hypothetical unbounded enstrophy with positive U.
- **GLOBAL REGULARITY — OPEN.** No new conjectural premise claimed closed. No general assumption of nonzero angular impulse is permitted in CMI formulation.
