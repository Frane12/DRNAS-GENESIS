# Independent audit: toroidal low-Fourier energy floor and sharper PSD terminal stress gate

Status 27 Dec 2026: **DOKAZANO** for the precisely stated sector on each smooth finite-energy pre-terminal NS history on ℝ³. **OTVORENO** arbitrary-data global regularity. Independent mathematical check of 734eb6a061fb6cb6b6b70c9b6c5d6c0fea71eef3. Additive strengthening of the stress necessary condition below; no new use of J_E/A or ¾D₃.

## 1. Data, normalizations and locality of assumptions

Take standard smooth unforced incompressible NS with viscosity ν>0 on [0,T*), with standard local strong regularity on every compact smooth prefix. No regularity is assumed at or beyond T*. For finite upper horizon T restrict to t<min(T*,T). Initial datum is real, solenoidal, nonzero and has finite energy U₀=||u₀||₂² and finite M₂=∫|x|²|u₀(x)|dx, plus L¹; in particular this includes Schwartz CMI data. Set U=||u||₂², Z=||∇u||₂². Only the original energy account U(t)+2ν∫₀ᵗZ=U₀ is used. Fourier convention c₀=(2π)^(-3/2). No assumed positive U floor, upper bound on Z, K_rec or uniform higher regularity.

For a real matrix A with A_ij=∫(u₀)_i x_j dx, divergence-free implies k·û₀(k)=0. Continuity and directional limits force û₀(0)=0; the first Taylor jet then gives nᵀAn=0 for every direction, i.e. Aᵀ=−A. The Taylor bound |e^(−ia)−1+ia|≤a²/2 proves |û₀(ρn)+ic₀ρAn|≤c₀ρ²M₂/2. This only uses initial moments, not absolute spatial first moments of future u(t).

## 2. Local energy cutoff independently checked

Take a fixed smooth radial χ, zero for |x|≤1, one for |x|≥2, between zero and one; denote C∇=||∇χ||∞ and CΔ=||Δχ||∞. For χ_R(x)=χ(x/R), multiply ordinary local energy conservation by χ_R:

    d/dt ∫χ_R |u|² + 2ν∫χ_R |∇u|²
       = ν∫(Δχ_R)|u|² + ∫∇χ_R·[(|u|²+2p)u].

The pressure representative p=Σ R_iR_j(u_i u_j) has ||p||_{3/2}≤C_P||u||₃² by the usual L^{3/2} Riesz-transform boundedness and Hölder; no L∞ Leray estimate. Inserting a compact outer cutoff first, then letting that outer radius diverge, is legitimate on every compact pre-terminal prefix: U is bounded and ∫||u||₃³ finite. Indeed Sobolev and interpolation yield

    ||u||₃³ ≤ ||u||₂^{3/2}||u||₆^{3/2} ≤ C_S^{3/2} U₀^{3/4} Z^{3/4},
    ∫₀ᵗ Z^{3/4} ds ≤ T^{1/4}(U₀/(2ν))^{3/4}.

The pressure flux has absolute spacetime integral ≤C_P∫||u||₃³. The local weighted dissipation on the left is nonnegative, so discarding it yields a bound using the original energy budget alone, **not an additional available debit**. With the initial cutoff term bounded by the initial exterior energy, one obtains

    ∫_{|x|≥2R}|u(t,x)|² dx ≤ a_R,
    a_R=∫_{|x|>R}|u₀|² dx + CΔ ν U₀ T/R²
        + C∇(1+2C_P) C_S^{3/2} U₀^{3/4} T^{1/4}(U₀/(2ν))^{3/4}/R.

The bound is uniform on the horizon, with a_R→0 determined solely by u₀,ν,T and fixed universal constants. This verifies all required space-time tail estimates without smoothness beyond a putative singular time.

## 3. Actual Fourier Duhamel law; angular factors and exact constant

Let the physical Reynolds stress T_s=∫u(s)⊗u(s) dx, PSD symmetric, tr T_s=U(s), ||T_s||_F≤U₀. Since ||u⊗u||_F=|u|² pointwise,

    ||widehat(u⊗u)(ρn,s)−c₀T_s||_F ≤ c₀(2ρRU₀+2a_R).

Use |e^(−ik·x)−1|≤min(|k||x|,2), splitting inside/outside 2R (both factors 2 are necessary here). Projected PDE gives the full L² Fourier Duhamel identity

    û(ρn,t)=e^(−νρ²t) û₀(ρn)
      −iρ ∫₀ᵗ e^(−νρ²(t−s)) Π_n widehat(u⊗u)(ρn,s)n ds,

with Π_n=I−nnᵀ. RHS defines a continuous representative away from k=0 since all the tensor Fourier terms are bounded by c₀U₀ and each underlying tensor belongs to L¹. No cut in modes, no frozen pressure. For g(n)=−iAn, the exact angular cancellation for each s is

    ∫ overline(g(n))·(−iΠ_n T_s n) dΩ
      = ∫(An)·T_s n dΩ
      = (4π/3)tr(Aᵀ T_s)=0.

Here n·An=0 and trace of a skew times symmetric matrix vanishes, regardless of T_s anisotropy. Independently using ∫n_i n_j=(4π/3)δ_ij yields G²=∫|g|²=4π||A||_F²/3. Set d=G/√(4π). Then the real inner product of û with g satisfies

    Re∫overline(g)·û dΩ ≥ c₀ρG²e^(−νρ²t)
       −c₀ρ√(4π)G[ρM₂/2 + T(2ρRU₀+2a_R)].

If A≠0, choose R with 2Ta_R≤d/8; choose ρ₀>0 such that νρ₀²T≤1/4 and ρ₀(M₂/2+2TRU₀)≤d/8. All choices depend only on stated data. e^(−x)≥1−x gives the heat factor ≥3/4, while the error bracket ≤d/4. Thus Re∫overline(g)·û≥c₀ρG²/2. Cauchy–Schwarz gives ∫|û|²≥c₀²ρ²G²/4 throughout 0<ρ≤ρ₀. Integrating with d³k=ρ²dρ dΩ, by Plancherel,

    U(t) ≥ c₀²G²ρ₀⁵/20
         = (2π)^(-3)(4π/3)||A||_F²ρ₀⁵/20
         = ||A||_F²ρ₀⁵/(120π²)>0.

Original constant verified exactly. Consequently ∫c dt=(1/(2ν))log(U₀/U(t)) is uniformly finite in this sector for c=Z/U. No claim that this alone controls Z or UZ.

## 4. Terminal Fourier jet and stronger PSD obstruction

Define S(t)=∫₀ᵗ T_s ds, finite by U≤U₀. From Duhamel, uniformly in n,t below T,

    û(ρn,t)/(−ic₀ρ)=An+Π_n S(t)n+e(ρ,n,t),
    |e|≤ρM₂/2 + νρ²T||A||_F
          + T(2ρRU₀+2a_R) + νρ²T² U₀.

Indeed the two heat-difference terms use 1−e^(−x)≤x, and all other terms follow from the preceding bounds. For each desired error choose first R large, then ρ small. No time continuity at T* or terminal u(t) smoothness assumed. Since T_s symmetric, ∫(An)·Π_n S n=0. The spherical fourth moment ∫n_i n_j n_k n_l=(4π/15)(δ_ijδ_kl+δ_ikδ_jl+δ_ilδ_jk) proves

    ∫|Π_n S n|² = (4π/3)tr S² − (4π/15)[(tr S)²+2tr S²]
                = (4π/5)||dev S||_F².
    ∫|An+Π_n S n|²=(4π/3)||A||_F²+(4π/5)||dev S||_F².

If T* finite and U(t)→0, then S(t)→S*=∫₀^T* T_s ds. A nonzero limiting jet above would yield uniformly positive low-ball energy by the same uniform angular error and Plancherel, contradiction. Thus terminal extinction necessarily requires A=0 and S*=aI.

**New strictly sharper PSD constraint.** Since T_s≥0, S*−S(τ)≥0 for every τ<T*. Hence a≥λ_max(S(τ)), and

    3λ_max(S(τ))−tr S(τ)
       ≤ 3a−tr S(τ)
       = ∫_τ^T* U(s) ds
       ≤ (T*−τ)U(τ).

This strengthens λ_max−λ_min≤(T*−τ)U(τ), because 3λ_max−tr S = (λ_max−λ_mid)+(λ_max−λ_min). It is exact minimal required trace of any PSD tensor that fills S(τ) to isotropy: aI−S≥0 iff a≥λ_max, and the minimal trace is attained at a=λ_max. This is purely necessary, not sufficient for dynamically realizable extinction.

For any actual τ<T with

    b=3λ_max(S(τ))−tr S(τ)−(T−τ)U(τ)>0,

PSD increments imply λ_max(S(t))≥λ_max(S(τ)), and tr S(t)≤tr S(τ)+(T−τ)U(τ) for every t≥τ in the horizon. Therefore λ_max(dev S(t))≥b/3, and since dev S is trace-free, ||dev S(t)||_F²≥(3/2)(b/3)²=b²/6. The RMS angular norm of the full leading jet is at least d_b=b/√30 even when A=0 (orthogonality ensures A cannot worsen this bound). Choose R and then ρ₀ so the uniform e bound is ≤d_b/2. Angular triangle inequality gives ||û(ρ·,t)||_{L²(S²)}≥ c₀ρ√(4π)d_b/2. On t≥τ, integrate:

    U(t)≥d_b²ρ₀⁵/(40π²)=b²ρ₀⁵/(1200π²).

On earlier smooth times U(t)≥U(τ)>0. This quantitative additional stress sector depends on a strictly verified actual historical margin and time horizon, not an assumed future stress sign. Finite U on any already smooth τ is automatic for nonzero initial data and in this case also follows directly from b>0 and the Fourier estimate at τ. No claim such a margin must occur in every fluid.

## 5. Scope and scaling

Critical fixed-ν scaling u_λ=λu(λx,λ²t) gives U_λ=λ⁻¹U, Z_λ=λZ, A_λ=λ⁻³A, S_λ=λ⁻³S, T_λ=λ⁻²T, (M₂)_λ=λ⁻⁴M₂, a_{R/λ,λ}=λ⁻¹a_R, and ρ₀,λ=λρ₀. Both floor formulae scale λ⁻¹, both stress sides λ⁻³. No identification of different scaled data with one trajectory.

A=0 genuinely possible: u₀=curl curl(φ e₃) with nonzero compactly supported smooth φ chosen so u₀≠0. Integration by parts twice gives all zeroth/first moments vanish. No universal A≠0 assumption is allowed. Symmetries can also force integrated S isotropic. Neither failure of these diagnostic criteria nor a finite-time positive floor proves regularity. The floor only excludes U→0 for the stated subclasses; a nonzero remaining U and unbounded Z remain a hypothetical possibility. The original signed Osgood complement, K_rec unbounded and quartic renewal gap are still open. Full J_E/A and ¾D₃ untouched. **GLOBAL REGULARITY — OPEN.**
