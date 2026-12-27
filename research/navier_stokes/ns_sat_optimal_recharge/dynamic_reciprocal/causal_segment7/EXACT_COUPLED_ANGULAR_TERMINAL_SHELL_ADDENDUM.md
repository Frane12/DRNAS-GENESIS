# GENESIS — coupled angular Duhamel cap, phase deficit and cubic refinement

27 Dec 2026. **DOKAZANO** stronger angular-integrated terminal cap and exact signed angular phase variance on each radial mode. No new dissipation. This supplements EXACT_FINITE_FOURIER_TERMINAL_SHELL_DUALS.md; same hypotheses and definitions, including hypothetical U→0 at finite T*. The global Osgood complement remains OPEN.

## 1. Common tensor angular improvement

At each real x,s put a=n·u, b=Π_nu; with sphere measure dΩ,

    ∫_S² |a b|² dΩ = |u|⁴ ∫_S² cos²ϑ sin²ϑ dΩ
                    = (8π/15)|u|⁴.

The azimuthal integral is 2π, and ∫_(-1)^1 (z²−z⁴)dz=4/15. Minkowski in complex angular L², applied to the **same** physical x-integral over u⊗u, gives

    ||Π_n widehat(u⊗u)(ρn,s)n||_(L²_n)
    ≤ c0∫ ||e^(−iρn·x)(n·u)Π_nu||_(L²_n) dx
    = c0√(8π/15) U(s).                                    (A)

Angular Fourier phases are unimodular in each integrand norm; their cancellation across x has not been declared absent. Bochner integral exists by the finite energy bound. This improves the squared angular constant from π (integrating factor 1/2² over 4π) to 8π/15, a factor 8/15. Integrating exact terminal Duhamel in time in the same Hilbert space,

    ||û(ρ·,τ)||_(L²_n) ≤ c0√(8π/15) ρ ∫_τ^T* e^(νρ²(s−τ)) U(s)ds.

No individual wave direction is treated as an independent energy budget. The updated coefficients in weighted ball and shell duals (3) and (4) are consequently

    1−1/λ ≤ √B_c θ² a² λ^(5/2) exp(2λθ)·2/(525π²ν²),
    1−(K_inst−1)/h² ≤ √B_c θ² a² h(1+h)^(3/2) exp(2θ(1+h))·2/(45π²ν²).

All optimizers and hypotheses from the preceding proof are unchanged. In particular with 0<K_inst−1≤1/2 and h=√(2(K_inst−1)), h≤1, a≤1,

    1/2 ≤ √B_c θ² a² h·2^(3/2) exp(4θ)·2/(45π²ν²),

hence a necessary quantitative gap

    K_inst−1 ≥ (45π²ν²)^2 / [256 B_c θ⁴ a⁴ exp(8θ)].

This weaker explicit gap follows algebraically from the preceding inequality, without needing a numerical root. Use the original shell dual instead if a=0, θ=0 or in other degeneracies. At positive U,Z,Δ one has θ>0 and a>0; on all true growing Z records K_inst=K_rec. Since B_c may diverge, this is not a uniform positive lower bound on K_rec−1 as T* approaches.

## 2. PSD bound and exact phase/cross-angle deficiency

For the common actual real stress T(s)=∫u⊗u, directionwise Cauchy–Schwarz also gives

    |Π_n widehat(u⊗u)(ρn,s)n|
      ≤ c0√[(nᵀTn)(U−nᵀTn)].

If T=(U/3)I, as on exact cubic symmetry, the factor √2/3 is strictly below 1/2. For general T the squared angular mean of this bound is

    c0²[ (4U²−2tr(T²))/15 ]
     = c0²[2U²/9−(2/15)||dev T||_F² ],

using the standard second and fourth sphere moments. Since PSD T implies tr(T²)≤U², this angular-mean bound is never smaller than c0²·2U²/15 from (A). Use the directional bound where a directional projection is needed; do not multiply their gains. This also shows that anisotropy cannot be counted as an independent angular dissipation budget.

A direct common signed identity retains all space-time angular correlations in the hypothetical terminal cancellation (1). For each fixed ρ>0, τ<T*, define

    dμ(x,s)=e^(νρ²(s−τ))|u(x,s)|² dx ds,   τ≤s<T*,
    I_ρ=∫dμ,
    g_(x,s)(n)=e^(−iρn·x)(n·u)Π_nu/[√(8π/15)|u|²],   u≠0.

Here g has unit angular L² norm. At u=0 define g arbitrarily, because μ gives it zero weight. Finite measure μ bounded by F exp(νρ²Δ). Expanding the complex Hilbert norm and using the real part of its inner product gives exactly

    ||û(ρ·,τ)||_(L²_n)²
     = c0² ρ² (8π/15) [ I_ρ² − D_ρ ],
    D_ρ = (1/2)∫∫ ||g_(x,s)−g_(y,r)||_(L²_n)² dμ(x,s)dμ(y,r).

Indeed ||∫g dμ||²=∫∫ Re⟨g,g'⟩ dμdμ=I_ρ²−D_ρ. The prefactor i in terminal (1) is unimodular. D_ρ∈[0,I_ρ²]. This is a joint signed phase/angular correlation defect over the actual single history, not an independently allocated viscous or positive storage contribution. Any stronger cumulative use must control it from actual NS dynamics; no such lower bound is inferred from nonnegativity alone.

## 3. Exact cubic finite-frequency low-band refinement

For the real cubic equivariant CORE family (proper cube rotations), uniqueness preserves T(s)=(U(s)/3)I on every smooth prefix, not merely at terminal time. Hence Π_n T(s)n=0 for all n at each s. In the integrand of (A) replace e^(−iρn·x) by e^(−iρn·x)−1 exactly. The weighted first spatial kinetic moment M1(s)=∫|x||u|² is finite uniformly on finite prefixes by the previous exact local-energy weighted proof, with only original energy and pressure flux; do not assume higher velocity moments.

    ||Π_n widehat(u⊗u)(ρn,s)n||_(L²_n)
       ≤ c0√(8π/15) ∫ min(ρ|x|,2)|u|²
       ≤ c0√(8π/15) min[ρ M1(s),2U(s)].

Taking also (A), the terminal cap genuinely gains a power of ρ at sufficiently low frequency where ρ M1(s)<U(s). For example

    ||û(ρ·,τ)||_(L²_n) ≤ c0√(8π/15) ρ² e^(νρ²Δ) F1,
    F1=∫_τ^T* M1(s)ds.

Use minimum with (A); do not sum bounds as separate debits. On applying the weighted ball dual,

    U−Z/R² ≤ 2 F1² R⁷ exp(2νΔR²)/(945π²),

since ∫₀¹r⁶(1−r²)dr=2/63 and c0²(8π/15)=1/(15π²). This is an extra conditional restriction for cubic trajectories and their true spatial stress moment. It does not impose a new control on the high record scales where c may grow. A further improvement by another ρ would need a proven second kinetic moment or a different dynamic argument, not assumed here.

**GLOBAL REGULARITY — OPEN.** Necessary terminal mode compatibility has been sharpened on the same physical shell and actual stress. No universal violation proved; neither finite-time nonextinction for all zero-impulse/cubic histories nor U>0 with unbounded enstrophy has been excluded. Full J_E/A and ¾D3 protected.