# Independent terminal finite Fourier shell and PSD angular audit

27 Dec 2026. **DOKAZANO**: conditional necessary terminal Fourier inequalities, common-tensor angular improvement, adaptive ball/shell moment constraints. **OTVORENO**: universal exclusion of finite-time energy extinction and arbitrary-data global regularity. Neither J_E/A nor ¾D3 is spent.

## 1. Hypotheses, terminal trace, all frequencies and times

Let u be the real classical unforced incompressible R³ NS solution on smooth prefixes [0,T*), ν>0, Schwartz (or appropriate smooth finite-energy, with u0 in L1) initial data, U=||u||₂², Z=||∇u||₂², c0=(2π)^(-3/2), and suppose T*<∞ and U(t)→0. Define T(s)=∫u⊗u dx, so T is real PSD, tr T=U. Write F(k,s)=widehat(u⊗u)(k,s), Π_n=I−nnᵀ, k=ρ n≠0. Real pointwise velocity gives

    ||Π_n F(ρn,s)n|| ≤ c0∫ |u·n| |Π_n u| ≤ c0 U(s)/2.

This does not treat the complex Fourier stress as PSD. The first inequality is the triangle inequality after applying the real geometric projection inside the Fourier integral. The second uses pointwise orthogonality and 2ab≤a²+b².

The full Duhamel formula from initial time supplies a continuous-in-k representative away from zero, at every preterminal time; the same RHS converges for each k≠0 at T* by Fourier continuity and bounded U(s) on a finite interval. Fatou and Plancherel show its terminal limit vanishes a.e.; continuity away from zero implies it is zero for every k≠0. Subtract the Duhamel formula at τ from the terminal formula using the heat semigroup. This is valid for each actual τ<T* and every nonzero k for these consistent representatives. Thus

    û(k,τ)=iρ ∫_τ^T* exp(νρ²(s−τ)) Π_n F(ρn,s)n ds,
    |û(k,τ)|≤(c0ρ/2) ∫_τ^T* exp(νρ²(s−τ)) U(s) ds.

No inverse heat operator on L² is invoked; each finite frequency is treated separately. The bound is not generally integrable over all k.

## 2. Stronger common PSD angular bound

Cauchy–Schwarz gives the sharper directional bound

    ||Π_n F(ρn,s)n||²≤c0² X_n(s)[U(s)−X_n(s)], X_n=nᵀT(s)n.

For cubic equivariant full 3D history T(s)=U(s)I/3 exactly, so the coefficient 1/2 improves to √2/3 (square 2/9). For any history, sphere-normalized angular mean of X_n(U−X_n) is exactly

    U²/3 − (U²+2 tr(T²))/15
    = 2U²/9 − (2/15)||dev T||_F² = M(s)².

Here use E_n n_i n_j=δ_ij/3 and E_n n_i n_j n_k n_l=(δ_ijδ_kl+δ_ikδ_jl+δ_ilδ_jk)/15. As nonnegative angular mean, M≥0. Minkowski in angular L² of the reverse Duhamel equation, with the *same* actual T(s) in every direction, yields

    ∫_{S²}|û(ρn,τ)|² dΩ ≤ 4π c0²ρ²
        [∫_τ^T* exp(νρ²(s−τ)) M(s) ds]².

This is strictly no weaker than M≤√2 U/3; smaller when dev T≠0. It is not a proof all angular restrictions can be saturated simultaneously, or that saturated bounds are realizable by an NS path.

## 3. Adaptive balls, shells and moment obstruction

Integrate the preceding radial bound with measure ρ² dρ over an arbitrary shell [R0,R1]:

    ∫_{R0≤|k|≤R1}|û(k,τ)|² dk
      ≤ 4π c0² ∫_{R0}^{R1} ρ⁴ [∫_τ^T* exp(νρ²(s−τ)) M(s)ds]² dρ.

Disjoint shells may be summed with no duplicated mass; multiply the integrand by ρ² for the corresponding enstrophy. Set Δ=T*−τ>0, c=Z(τ)/U(τ), f(x)=(e^x−1)/x with f(0)=1. Monotonic energy gives ∫ exp(...)M≤√2 Uτ Δ f(νΔρ²)/3. Therefore

    U_{≤R} ≤ Uτ² Δ²/(9π²) ∫_0^R ρ⁴ f(νΔρ²)² dρ
           ≤ Uτ² Δ² R⁵ exp(2νΔR²)/(45π²).

The simpler directional 1/2 bound would produce 1/(40π²) instead; the 1/(45π²) improvement follows from the actual common tensor and its angular mean. Actual anisotropic information may replace the universal M(s) upper bound. Fourier Chebyshev gives U_{>R}≤Zτ/R², so for any a>1 choose R²=a c:

    1−1/a ≤ Uτ Δ² (a c)^(5/2) exp(2νa cΔ)/(45π²).

There is one such inequality for every a>1 (optimization over a permitted). With η=Uτ/(ν^(5/2)√Δ), b=ν c Δ this becomes

    η ≥ 45π²(1−1/a)/(a b)^(5/2) exp(−2a b).

Exact profile sharpens this cap by f instead of exp. To retain all the radial mass+multipole constraints, use the monotone cost rearrangement: in variable x=ρ√(νΔ), the radial energy density cap normalized by Uτ is (η/(9π²)) x⁴f(x²)². Let x* be the unique positive solution ∫₀^{x*} x⁴ f(x²)² dx=9π²/η. Among all nonnegative radial densities under that cap with total normalized mass 1, the minimum second moment is achieved by filling the cap on [0,x*]. Indeed subtract that filled density from any admissible one and integrate against x²−x*²; the integrand is nonnegative inside and outside, and total mass difference is zero. Thus also

    b ≥ (∫₀^{x*} x⁶ f(x²)² dx)/(∫₀^{x*} x⁴ f(x²)² dx).

This is a sharper scalar necessary condition, not a sufficient terminal field condition. It is compatible dimensionally with U→0 and b bounded away from zero; when b is bounded above it gives a positive lower bound for η, hence Uτ≳√Δ. E.g. if Uτ=C√Δ then energy identity U'=-2νZ imposes b=1/4; increasing C permits every ball inequality and the filled-cap moment inequality (x*→0 as η→∞). This is only a scalar compatibility check, not an actual NS extinction witness. In particular no contradiction follows from these moment inequalities and energy identity alone. The bound does rule out extinction at a specific τ if the actual known Fourier shell has too much energy to satisfy the necessary envelope for the stated T*. For arbitrary profiles with b large, the exponential envelope may be very weak.

## 4. Limits and relation to open regularity problem

The pointwise norm bound loses all joint phases across different k; the PSD angular bound restores a limited common-tensor constraint, not the full Fourier correlations. Neither establishes that the same stress u⊗u can realize the terminal cancellation at all frequencies. Conversely their validity does not establish a contradiction for all actual zero-impulse cubic equivariant fields. Uniform UZ/Osgood control on the complete unclosed product-record complement remains an independent open obligation; a proof excluding U→0 alone would not exclude U>0 with unbounded Z.

Only the original energy monotonicity and the full exact pressure-projected Duhamel formula were used. No assumption of positive lower U, bounded K_rec, regularity at T*, or cascade localization; full J_E/A and ¾D3 preserved. GLOBAL REGULARITY — OPEN.
